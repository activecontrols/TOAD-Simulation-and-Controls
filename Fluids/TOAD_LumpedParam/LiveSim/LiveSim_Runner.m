function LiveSim_Runner(varargin)
% LIVESIM_RUNNER Real-Time Hardware-in-the-Loop Simulation Runner for TOAD + LILYPAD GSE
% Interfaces the MATLAB Lumped Parameter model with the Ground Control UI via UDP.
%
% Features:
%   - Automated C++ MEX Dependency Tracking: Checks if core source files have been
%     modified since last compilation. Recompiles automatically if changes are detected;
%     otherwise reuses last available compiled binary.
%   - Telemetry Stream (Sim -> UI): UDP 127.0.0.1:9000 (148-byte EC+GSE packet at 20 Hz)
%   - Valve Command (UI -> Sim):   UDP 127.0.0.1:9001 (12- or 16-byte packet via NIO channel)
%   - Real-Time Pacing: 100 Hz (dt = 0.010 s) synchronized with wall-clock time.
%
% Optional Name-Value Arguments:
%   'ForceCompile' - Logical (true to force C++ MEX recompile, default false)
%   'MaxSteps'     - Numeric (maximum steps to execute, default Inf for continuous run)
%   'Quiet'        - Logical (suppress routine step printouts, default false)
%   'ExternalIGN'  - Logical (true to pass bit 17 as explicit IGN, default false)

    % Parse optional input arguments
    p = inputParser;
    addParameter(p, 'ForceCompile', false, @islogical);
    addParameter(p, 'MaxSteps', Inf, @isnumeric);
    addParameter(p, 'Quiet', false, @islogical);
    addParameter(p, 'ExternalIGN', false, @islogical);
    parse(p, varargin{:});
    opts = p.Results;

    fprintf('=====================================================\n');
    fprintf('   TOAD Lumped Parameter Real-Time Simulation Runner \n');
    fprintf('=====================================================\n');

    % Add TOAD_LumpedParam subdirectories (assumes cwd is TOAD_LumpedParam)
    coreDir = fullfile(pwd, 'Core');
    addpath(coreDir, fullfile(pwd, 'LiveSim'), fullfile(pwd, 'Fluid Properties'), ...
        fullfile(pwd, 'Thermal'), fullfile(pwd, 'Helpers'), '-end');
    clear CalculateLinkFlow;

    %% --- 1. Check & Conditional C++ MEX Compilation ---
    checkAndCompileMEX(coreDir, opts.ForceCompile);

    %% --- 2. Initialize System Topology ---
    fprintf('Initializing Flight + LILYPAD GSE System Topology...\n');
    [System, State] = BuildTOADSystem();

    dt = 0.010; % 100 Hz simulation rate
    psi2Pa = 6894.757;
    telemStride = max(1, round(0.050 / dt)); % 20 Hz telemetry
    printStride = max(1, round(5.0 / dt));

    % Cache regulator link index for tunable RG-N2-01 setpoint
    rgN201Idx = find(strcmp({System.LinkArray.Name}, 'GSE_RG_N2_01'), 1);

    %% --- 3. Setup Zero-Toolbox Java UDP Sockets ---
    fprintf('Configuring UDP Sockets (Telemetry: 9000 [164B], Commands: 9001)...\n');
    sendSocket = [];
    sendPkt    = [];
    cmdChannel = [];
    cmdBuf     = [];

    try
        sendSocket = java.net.DatagramSocket();
        destAddr   = java.net.InetAddress.getByName('127.0.0.1');
        destPort   = 9000;
        sendPkt    = java.net.DatagramPacket(zeros(1, 164, 'int8'), 164, destAddr, destPort);
    catch ME
        warning('LiveSim_Runner:SocketInit', 'Could not open telemetry socket: %s', ME.message);
    end

    try
        cmdChannel = java.nio.channels.DatagramChannel.open();
        cmdChannel.configureBlocking(false);
        cmdChannel.socket().setReuseAddress(true);
        cmdChannel.socket().bind(java.net.InetSocketAddress('127.0.0.1', 9001));
        cmdBuf = java.nio.ByteBuffer.allocate(2048);
        fprintf('Command receiver listening on UDP 127.0.0.1:9001 (non-blocking NIO channel).\n');
    catch ME
        warning('LiveSim_Runner:CmdBind', 'Could not bind UDP port 9001 (%s). Running in broadcast-only mode.', ME.message);
    end

    % Cleanup sockets reliably on exit / Ctrl+C
    cleanupObj = onCleanup(@() cleanupSockets(sendSocket, cmdChannel));

    % Initial Link States & Autosequencer State
    LinkStates = struct('BV_O2_04', 0.0, 'BV_FU_04', 0.0);
    if opts.ExternalIGN
        LinkStates.IGN = 0.0;
    end
    SeqState = AutosequenceParser('init');

    if isinf(opts.MaxSteps)
        fprintf('Ready! Starting 100 Hz Real-Time Execution Loop. Press Ctrl+C to stop.\n');
    else
        fprintf('Ready! Executing test batch (%d steps)...\n', opts.MaxSteps);
    end

    tStart     = tic;
    tNext      = 0.0;
    lastWall   = 0.0;
    lastSimT   = 0.0;
    stepCount  = 0;

    try
        while stepCount < opts.MaxSteps
            stepCount = stepCount + 1;

            %% A. Non-blocking Receive: Drain UI Valve & Autoseq Commands
            if ~isempty(cmdChannel)
                while true
                    cmdBuf.clear();
                    sender = cmdChannel.receive(cmdBuf);
                    if isempty(sender)
                        break; % No more packets queued
                    end
                    cmdBuf.flip();
                    nRem = cmdBuf.remaining();
                    if nRem <= 0
                        continue;
                    end

                    rawBytes = zeros(1, nRem, 'int8');
                    for b = 1:nRem
                        rawBytes(b) = cmdBuf.get();
                    end
                    rawU8 = typecast(rawBytes, 'uint8');

                    % Check for Autoseq framed packet (magic = 0xA55A)
                    if nRem >= 8 && typecast(rawU8(1:2), 'uint16') == uint16(hex2dec('A55A'))
                        msgType = rawU8(3);
                        if msgType == 1
                            [SeqState, ~] = AutosequenceParser('load', SeqState, rawU8);
                        elseif msgType == 2
                            SeqState = AutosequenceParser('ctrl', SeqState, rawU8);
                        end
                    elseif (nRem == 12 || nRem == 16) && ~AutosequenceParser('is_locked', SeqState)
                        cmdMask = typecast(rawBytes(1:4), 'uint32');
                        oxThrt  = typecast(rawBytes(5:8), 'single');
                        fuThrt  = typecast(rawBytes(9:12), 'single');

                        LinkStates = applyValveMask(LinkStates, cmdMask, oxThrt, fuThrt, System, opts.ExternalIGN);

                        if nRem == 16 && ~isempty(rgN201Idx)
                            regSetPsi = double(typecast(rawBytes(13:16), 'single'));
                            if isfinite(regSetPsi) && regSetPsi > 14.7
                                regSetPa = max(14.7, min(6000.0, regSetPsi)) * psi2Pa;
                                State.LinkArray(rgN201Idx).P_set  = regSetPa;
                                System.LinkArray(rgN201Idx).P_set = regSetPa;
                                System.Links.GSE_RG_N2_01.P_set   = regSetPa;
                            end
                        end
                    end
                end
            end

            %% B. Tick Onboard Autosequencer (100 Hz) & Step Physics
            if AutosequenceParser('is_locked', SeqState)
                sensorVec = extractSensorVector(State, System, psi2Pa, rgN201Idx);
                [SeqState, LinkStates] = AutosequenceParser('tick', SeqState, dt, sensorVec, LinkStates, System);
            elseif ~opts.ExternalIGN && isfield(LinkStates, 'IGN')
                LinkStates = rmfield(LinkStates, 'IGN');
            end

            [State, ~, System] = StepSimulation(State, dt, System, LinkStates);
            tNext = tNext + dt;

            %% C. Pack 164-byte Combined EC (100B) + GSE (48B) + Autoseq (16B) Telemetry Packet
            if ~isempty(sendSocket) && mod(stepCount, telemStride) == 0
                pktBytes = assembleTelemetryPacket(State, System, SeqState, stepCount, psi2Pa, rgN201Idx);
                sendPkt.setData(typecast(pktBytes, 'int8'));
                sendSocket.send(sendPkt);
            end

            %% D. Real-Time Pacing (Wall-clock synchronization; never mutate State.Time)
            elapsed = toc(tStart);
            if elapsed > tNext + 0.050
                tNext = elapsed; % Runaway catch-up protection on wall deadline only
            end

            sleepSec = tNext - elapsed;
            if sleepSec >= 0.001
                java.lang.Thread.sleep(int64(floor(sleepSec * 1000)));
            end

            if ~opts.Quiet && mod(stepCount, printStride) == 0 % Periodic 5-second status update
                nowWall = toc(tStart);
                dWall   = max(nowWall - lastWall, 1e-6);
                dSim    = State.Time - lastSimT;
                rtRatio = dSim / dWall;
                lastWall = nowWall;
                lastSimT = State.Time;

                pt_n2  = State.Nodes.TK_N2.P / psi2Pa;
                pt_ox  = State.Nodes.TK_O2_01.P / psi2Pa;
                pt_fu  = State.Nodes.TK_FU_01.P / psi2Pa;
                pt_pc  = State.Nodes.SKIPPER.P / psi2Pa;
                fprintf('t = %.2f s (%.2fx RT) | COPV: %.0f psi | LOX: %.1f psi | FU: %.1f psi | Pc: %.1f psi\n', ...
                    State.Time, rtRatio, pt_n2, pt_ox, pt_fu, pt_pc);
            end
        end
    catch ME
        if ~strcmp(ME.identifier, 'MATLAB:interruption')
            fprintf('Loop ended: %s\n', ME.message);
        else
            fprintf('\nSimulation stopped by user.\n');
        end
    end
end

%% =========================================================================
%% --- HELPER: Check and Conditional MEX Compilation ---
%% =========================================================================
function checkAndCompileMEX(coreDir, force)
    if nargin < 2, force = false; end

    mexBinaryName = ['CalculateLinkFlow_mex.' mexext];
    mexFile = fullfile(coreDir, mexBinaryName);
    cppFile = fullfile(coreDir, 'CalculateLinkFlow_mex.cpp');

    if ~exist(cppFile, 'file')
        warning('LiveSim_Runner:MissingMEXSource', ...
            'CalculateLinkFlow_mex.cpp not found in "%s". Running without MEX auto-compile.', coreDir);
        return;
    end

    needsCompile = force;
    triggerReason = '';

    if force
        triggerReason = 'User forced recompile via ForceCompile=true';
    elseif ~exist(mexFile, 'file')
        needsCompile = true;
        triggerReason = sprintf('Compiled binary "%s" not found', mexBinaryName);
    else
        mexInfo = dir(mexFile);
        mexDate = mexInfo.datenum;

        srcFiles = {
            cppFile, ...
            fullfile(coreDir, 'CalculateLinkFlow.m')
        };

        for k = 1:numel(srcFiles)
            srcPath = srcFiles{k};
            if exist(srcPath, 'file')
                srcInfo = dir(srcPath);
                if srcInfo.datenum > mexDate
                    needsCompile = true;
                    triggerReason = sprintf('Source file "%s" is newer than binary (%s vs %s)', ...
                        srcInfo.name, srcInfo.date, mexInfo.date);
                    break;
                end
            end
        end
    end

    if needsCompile
        fprintf('\n-----------------------------------------------------\n');
        fprintf('  [C++ MEX Kernel Update Check: RECOMPILE TRIGGERED]\n');
        fprintf('  Reason: %s\n', triggerReason);
        fprintf('  Compiling %s with MSVC 2022...\n', mexBinaryName);
        tStartComp = tic;
        try
            mex('-O', cppFile, '-outdir', coreDir);
            tComp = toc(tStartComp);
            fprintf('  Compilation successful in %.2f s -> %s\n', tComp, mexFile);
            clear CalculateLinkFlow_mex;
            clear CalculateLinkFlow;
        catch ME
            warning('LiveSim_Runner:MEXCompilationFailed', ...
                'MEX compilation failed: %s\nFalling back to existing binary or interpreted MATLAB solver.', ME.message);
        end
        fprintf('-----------------------------------------------------\n\n');
    else
        fprintf('C++ MEX kernel is up to date (%s). Using last available compile.\n', mexBinaryName);
        clear CalculateLinkFlow_mex;
        clear CalculateLinkFlow;
    end
end

%% =========================================================================
%% --- HELPER: Extract 32-Channel Sensor Vector (Matches FlightHistoryChannels[]) ---
%% =========================================================================
function sensorVec = extractSensorVector(State, System, psi2Pa, rgN201Idx)
    sensorVec = zeros(1, 32);
    % 1..12: EC PTs (0..11 in FlightHistoryChannels)
    sensorVec(1)  = State.Nodes.TK_N2.P / psi2Pa;
    sensorVec(2)  = State.Nodes.Inter_N2_Reg.P / psi2Pa;
    sensorVec(3)  = State.Nodes.Purge_Manifold.P / psi2Pa;
    sensorVec(4)  = State.Nodes.TK_O2_01.P / psi2Pa;
    sensorVec(5)  = State.Nodes.OX_Manifold.P / psi2Pa;
    sensorVec(6)  = State.Nodes.Inter_OX.P / psi2Pa;
    sensorVec(7)  = 0.0;
    sensorVec(8)  = State.Nodes.TK_FU_01.P / psi2Pa;
    sensorVec(9)  = State.Nodes.FU_Manifold.P / psi2Pa;
    sensorVec(10) = State.Nodes.SKIPPER.P / psi2Pa;
    sensorVec(11) = State.Nodes.DART_Chamber.P / psi2Pa;
    sensorVec(12) = State.Nodes.Inter_FU.P / psi2Pa;
    % 13..16: EC TCs (12..15 in FlightHistoryChannels)
    sensorVec(13) = State.Nodes.TK_N2.T;
    sensorVec(14) = State.Nodes.TK_O2_01.Liquid.T;
    sensorVec(15) = State.Nodes.FU_Manifold.T;
    sensorVec(16) = State.Nodes.OX_Manifold.T;
    % 17..21: EC throttle angles [deg] & fill fractions (16..20)
    ox_ang = 0.0; fu_ang = 0.0;
    if isfield(System.Links, 'BV_O2_04'), ox_ang = System.Links.BV_O2_04.State; end
    if isfield(System.Links, 'BV_FU_04'), fu_ang = System.Links.BV_FU_04.State; end
    sensorVec(17) = ox_ang * 90.0;
    sensorVec(18) = fu_ang * 90.0;
    sensorVec(19) = State.Nodes.TK_O2_01.Liquid.V / max(State.Nodes.TK_O2_01.V, 1e-9);
    sensorVec(20) = State.Nodes.TK_FU_01.Liquid.V / max(State.Nodes.TK_FU_01.V, 1e-9);
    sensorVec(21) = max(0.0, min(1.0, State.Nodes.TK_N2.P / (4500.0 * psi2Pa)));
    % 22..28: GSE PTs (21..27)
    sensorVec(22) = State.Nodes.GSE_N2_RegLine.P / psi2Pa;
    sensorVec(23) = State.Nodes.GSE_LOX_SupplyLine.P / psi2Pa;
    sensorVec(24) = State.Nodes.GSE_N2_KBottles.P / psi2Pa;
    sensorVec(25) = State.Nodes.GSE_Service_Manifold.P / psi2Pa;
    sensorVec(26) = State.Nodes.GSE_LOX_Dewar.P / psi2Pa;
    sensorVec(27) = State.Nodes.GSE_N2_FillLine.P / psi2Pa;
    sensorVec(28) = State.Nodes.GSE_LOX_FillLine.P / psi2Pa;
    % 29: GSE TC (28)
    sensorVec(29) = State.Nodes.GSE_LOX_SupplyLine.T;
    % 30..32: GSE fills & reg setpoint (29..31)
    sensorVec(30) = max(0.0, min(1.0, State.Nodes.GSE_N2_KBottles.P / (6000.0 * psi2Pa)));
    sensorVec(31) = State.Nodes.GSE_LOX_Dewar.Liquid.V / max(State.Nodes.GSE_LOX_Dewar.V, 1e-9);
    if ~isempty(rgN201Idx)
        sensorVec(32) = State.LinkArray(rgN201Idx).P_set / psi2Pa;
    else
        sensorVec(32) = 4500.0;
    end
end

%% =========================================================================
%% --- HELPER: Assemble 164-Byte Combined EC (100B) + GSE (48B) + Autoseq (16B) Packet ---
%% =========================================================================
function pktBytes = assembleTelemetryPacket(State, System, SeqState, stepCount, psi2Pa, rgN201Idx)
    sv = extractSensorVector(State, System, psi2Pa, rgN201Idx);

    % --- Part 1: ec_telemetry_t (100 bytes, canonical ec_sensors.h order) ---
    hdr = uint8([0, mod(stepCount, 256), 0, 0]);
    pt_vals = single(sv(1:12));
    tc_vals = single([sv(13:16), State.Nodes.SKIPPER.T, 0.0]);
    vMask = buildVehicleValveMask(System, State);
    vAngles = single(sv(17:18));
    fill_levels = single(sv(19:21));

    ecBytes = [ ...
        hdr, ...
        typecast(pt_vals, 'uint8'), ...
        typecast(tc_vals, 'uint8'), ...
        typecast(vMask, 'uint8'), ...
        typecast(vAngles, 'uint8'), ...
        typecast(fill_levels, 'uint8') ];

    % --- Part 2: gse_telemetry_t (48 bytes, canonical gse_sensors.h order) ---
    gse_pts = single(sv(22:28));
    gse_tc_o2_01 = single(sv(29));
    gseMask = buildGseValveMask(System);
    gseFloats = single(sv(30:32));

    gseBytes = [ ...
        typecast(gse_pts, 'uint8'), ...
        typecast(gse_tc_o2_01, 'uint8'), ...
        typecast(gseMask, 'uint8'), ...
        typecast(gseFloats, 'uint8') ];

    % --- Part 3: autoseq_status_t (16 bytes) ---
    seqBytes = AutosequenceParser('pack_status', SeqState);

    pktBytes = [ecBytes, gseBytes, seqBytes];
end

%% =========================================================================
%% --- HELPER: Valve Mask Decoding & Encoding (1 = VALVE_OPEN) ---
%% =========================================================================
function LinkStates = applyValveMask(LinkStates, mask, oxThrt, fuThrt, System, externalIGN)
    bitMap = {
        0,  'SV_N2_01';     1,  'SV_N2_02';     2,  'SV_N2_03';     3,  'SV_N2_04';
        4,  'SV_N2_05';     5,  'SV_N2_06';     6,  'SV_N2_07';     7,  'SV_DART_OX';
        8,  'SV_DART_FU';   9,  'BV_N2_01';     10, 'BV_N2_02';     11, 'BV_O2_01';
        12, 'BV_O2_02';     13, 'BV_O2_03';     14, 'BV_FU_01';     15, 'BV_FU_03';
        18, 'GSE_BV_N2_01'; 19, 'GSE_BV_N2_02'; 21, 'GSE_MV_N2_01';
        22, 'GSE_BV_O2_01'; 23, 'GSE_BV_O2_02';
    };

    for k = 1:size(bitMap, 1)
        b = bitMap{k, 1};
        fn = bitMap{k, 2};
        if isfield(System.Links, fn)
            isOpen = bitand(mask, bitshift(uint32(1), b)) > 0;
            LinkStates.(fn) = double(isOpen);
        end
    end

    % Bit 20: GSE_SV_N2_01 (Pneumatic Piston QD Release; 1 = piston fired -> BOTH QDs disconnected)
    % QDs only seal on the GSE side: when disconnected, vehicle LOX_QD_Port opens to Atmosphere via LOX_QD_Vent.
    pistonFired = bitand(mask, bitshift(uint32(1), 20)) > 0;
    qdConnected = double(~pistonFired);
    LinkStates.QD_N2_01    = qdConnected;
    LinkStates.QD_O2_01    = qdConnected;
    LinkStates.LOX_QD_Vent = double(pistonFired);

    oxVal = double(oxThrt);
    if ~isfinite(oxVal), oxVal = 0.0; end
    fuVal = double(fuThrt);
    if ~isfinite(fuVal), fuVal = 0.0; end

    LinkStates.BV_O2_04 = max(0.0, min(1.0, oxVal));
    LinkStates.BV_FU_04 = max(0.0, min(1.0, fuVal));

    bit17 = bitand(mask, bitshift(uint32(1), 17)) > 0;
    if externalIGN || bit17
        LinkStates.IGN = double(bit17);
    elseif isfield(LinkStates, 'IGN')
        LinkStates = rmfield(LinkStates, 'IGN');
    end
end

function vMask = buildVehicleValveMask(System, State)
    bitMap = {
        0,  'SV_N2_01';  1,  'SV_N2_02';  2,  'SV_N2_03';  3,  'SV_N2_04';
        4,  'SV_N2_05';  5,  'SV_N2_06';  6,  'SV_N2_07';  7,  'SV_DART_OX';
        8,  'SV_DART_FU';9,  'BV_N2_01';  10, 'BV_N2_02';  11, 'BV_O2_01';
        12, 'BV_O2_02';  13, 'BV_O2_03';  14, 'BV_FU_01';  15, 'BV_FU_03';
    };

    vMask = uint32(0);
    for k = 1:size(bitMap, 1)
        b = bitMap{k, 1};
        fn = bitMap{k, 2};
        if isfield(System.Links, fn) && System.Links.(fn).State > 0.5
            vMask = bitor(vMask, bitshift(uint32(1), b));
        end
    end

    if isfield(State, 'Nodes') && isfield(State.Nodes, 'SKIPPER') && ...
       isfield(State.Nodes.SKIPPER, 'isLit') && State.Nodes.SKIPPER.isLit
        vMask = bitor(vMask, bitshift(uint32(1), 17));
    end
end

function gseMask = buildGseValveMask(System)
    gseMap = {
        0, 'GSE_BV_N2_01'; 1, 'GSE_BV_N2_02'; 3, 'GSE_MV_N2_01';
        4, 'GSE_BV_O2_01'; 5, 'GSE_BV_O2_02';
    };

    gseMask = uint32(0);
    for k = 1:size(gseMap, 1)
        b = gseMap{k, 1};
        fn = gseMap{k, 2};
        if isfield(System.Links, fn) && System.Links.(fn).State > 0.5
            gseMask = bitor(gseMask, bitshift(uint32(1), b));
        end
    end

    % Bit 2: GSE_SV_N2_01 (Pneumatic Piston; 1 = fired / QDs disconnected)
    if isfield(System.Links, 'QD_N2_01') && System.Links.QD_N2_01.State < 0.5
        gseMask = bitor(gseMask, bitshift(uint32(1), 2));
    end
end

function cleanupSockets(s1, s2)
    try if ~isempty(s1), s1.close(); end; catch; end
    try if ~isempty(s2), s2.close(); end; catch; end
    fprintf('Sockets closed cleanly.\n');
end
