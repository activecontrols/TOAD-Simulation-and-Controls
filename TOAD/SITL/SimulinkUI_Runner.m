function SimulinkUI_Runner(action)
% SIMULINKUI_RUNNER  Software-in-the-loop link: TOAD_Simulation <-> Control Panel UI.
%   Telemetry (sim -> UI): UDP 127.0.0.1:9000, 39 singles (156 bytes)
%   Commands  (UI -> sim): UDP 127.0.0.1:9001, ASCII
%
% Run the model's usual init scripts first, then call SimulinkUI_Runner.
% In the UI (Serial Input mode, no vehicle port open) send:
%   start_flight_loop   (pre-flight telemetry begins)
%   arm                 (simulation runs)
%   k / kill / abort / disarm  (stops active run or exits pre-flight)
% Ctrl+C in MATLAB stops the runner.

    persistent B

    if nargin == 1
        if isempty(B) || ~isfield(B, 'tx') || isempty(B.tx)
            return;
        end
        switch action
            case 'attach'   % called from the model StartFcn (after compile)
                B.nextSend = 0;
                B.t0 = tic;
                B.trgSpec = [];
                B.listener = add_exec_event_listener([B.mdl '/Sum2'], ...
                    'PostOutputs', @(~,~) SimulinkUI_Runner('step'));
            case 'step'
                B = onStep(B);
        end
        return;
    end

    % Ensure this file stays resolvable when StartFcn runs from base workspace
    thisDir = fileparts(mfilename('fullpath'));
    addedPath = false;
    if ~contains([path pathsep], [thisDir pathsep])
        addpath(thisDir);
        addedPath = true;
    end
    pathCleaner = onCleanup(@() restorePath(thisDir, addedPath)); 

    B = struct('mdl', 'TOAD_Simulation', 'period', 0.25, 'nextSend', 0, ...
               't0', [], 'last', preflightPacket(0), 'listener', [], ...
               'tx', [], 'pkt', [], 'rx', [], 'buf', [], 'trgSpec', []);

    % --- Sockets (Java, no toolbox needed) ---
    tx = java.net.DatagramSocket();
    txCleaner = onCleanup(@() safeClose(tx)); %#ok<NASGU>
    rx = java.nio.channels.DatagramChannel.open();
    rxCleaner = onCleanup(@() safeClose(rx)); %#ok<NASGU>
    rx.configureBlocking(false);
    rx.socket().bind(java.net.InetSocketAddress('127.0.0.1', 9001));
    buf = java.nio.ByteBuffer.allocate(256);

    B.tx  = tx;
    B.pkt = java.net.DatagramPacket(zeros(1, 156, 'int8'), 156, ...
                java.net.InetAddress.getByName('127.0.0.1'), 9000);
    B.rx  = rx;
    B.buf = buf;

    % --- Temporary model settings, restored on exit (model is never saved) ---
    load_system(B.mdl);
    names = {'StartFcn', 'BlockReduction', 'OptimizeBlockIOStorage', 'SimulationMode'};
    old = cellfun(@(n) get_param(B.mdl, n), names, 'UniformOutput', false);
    dirty = get_param(B.mdl, 'Dirty');
    modelCleaner = onCleanup(@() restoreModel(B.mdl, names, old, dirty)); %#ok<NASGU>
    set_param(B.mdl, 'StartFcn', sprintf('%s\nSimulinkUI_Runner(''attach'');', old{1}), ...
        'BlockReduction', 'off', 'OptimizeBlockIOStorage', 'off', 'SimulationMode', 'normal');

    fprintf('Waiting for start_flight_loop on UDP 9001...\n');
    started = false;
    clock0 = tic;
    lastPreflight = -inf;
    while true
        armedNow = false;
        while true
            cmd = readCommand(rx, buf);
            if isempty(cmd), break; end
            switch cmd
                case 'start_flight_loop'
                    started = true;
                    clock0 = tic;
                    lastPreflight = -inf;
                    fprintf('Flight loop starting. Send arm.\n');
                case 'arm'
                    if started
                        armedNow = true;
                        break;
                    else
                        fprintf('Send start_flight_loop before arm.\n');
                    end
                case {'k', 'kill', 'abort', 'disarm'}
                    started = false;
                    send(B, preflightPacket(toc(clock0)));
                    fprintf('Disarmed / flight loop stopped.\n');
                otherwise
                    fprintf('Ignored command: %s\n', cmd);
            end
        end

        if armedNow
            fprintf('Armed. Running simulation.\n');
            B.nextSend = 0;
            B.t0 = [];
            B.last = preflightPacket(0);
            try
                out = sim(B.mdl);
                assignin('base', 'simOut', out);
            catch ME
                B.listener = [];
                B.last(2) = 0;
                send(B, B.last);
                rethrow(ME);
            end

            B.listener = [];
            B.last(2) = 0;              % disarmed
            send(B, B.last);
            fprintf('Finished following trajectory.\n');
            started = false;
            lastPreflight = -inf;
            while ~isempty(readCommand(rx, buf)), end   % drop stale commands
        elseif started && (toc(clock0) - lastPreflight >= B.period)
            % Pre-flight: on ground, same GPS override as TrajectoryFollower.cpp
            lastPreflight = toc(clock0);
            send(B, preflightPacket(lastPreflight));
        end
        pause(0.05);
    end
end

function p = preflightPacket(elapsed)
    p = zeros(1, 39, 'single');
    p(1)  = single(elapsed);
    p(3)  = 1;       % GND
    p(4)  = 1;       % quaternion w
    p(10) = 0.31;    % est up
    p(25) = 0.31;    % gps up
end

function B = onStep(B)
    % Check for kill/abort/disarm before telemetry throttling
    while true
        cmd = readCommand(B.rx, B.buf);
        if isempty(cmd), break; end
        if any(strcmp(cmd, {'k', 'kill', 'abort', 'disarm'}))
            fprintf('Abort command (%s) received. Stopping simulation.\n', cmd);
            set_param(B.mdl, 'SimulationCommand', 'stop');
            return;
        end
    end

    t = get_param(B.mdl, 'SimulationTime');
    if t < B.nextSend, return; end
    B.nextSend = t + B.period;
    if isempty(B.t0)
        B.t0 = tic;
    end

    xest = readPort([B.mdl '/Sum2'], 'in', 1);            % 1:4 quat, 5:7 pos, 8:10 vel
    y    = readPort([B.mdl '/Sensors'], 'in', 1);         % accel, gyro, mag, GPS
    u    = readPort([B.mdl '/Gain1'], 'in', 1);           % controller command
    us   = readPort([B.mdl '/Gain1'], 'out', 1);          % deg, deg, thrust fraction, roll
    [trg, B] = readTargetState(B);                        % X_trg (target_pos_log is a ToWorkspace sink with no runtime object)

    if numel(xest) < 10
        error('SimulinkUI_Runner:badWidth', 'Sum2 input has %d elements (expected >= 10).', numel(xest));
    end
    if numel(u) < 4 || numel(us) < 3
        error('SimulinkUI_Runner:badWidth', 'Gain1 in/out has %d/%d elements (expected >= 4/3).', numel(u), numel(us));
    end

    % ASSUMED signal order; verify against the referenced subsystems
    % (In ASTRAv2_SMEX.cpp: u_cmd[0] = co.gimbal_yaw_deg, u_cmd[1] = co.gimbal_pitch_deg,
    %  though ASTRAv2_Controller.cpp labels channel 0 as pitch and channel 1 as yaw.)
    iYaw = 1; iPitch = 2;

    p = zeros(1, 39, 'single');
    p(1)     = t;
    p(2)     = 1;                  % armed
    p(3)     = 0;                  % GND
    p(4:13)  = xest(1:10);
    nImu = min(numel(y), 9);
    if nImu > 0
        p(14:13+nImu) = y(1:nImu); % accel xyz, gyro yaw/pitch/roll, mag xyz
    end
    nGps = min(max(numel(y) - 9, 0), 6);
    if nGps > 0
        p(23:22+nGps) = y(10:9+nGps); % GPS = [pos; vel]
    end
    p(29)    = us(iYaw);
    p(30)    = us(iPitch);
    p(31)    = u(3);               % thrust N
    p(32)    = u(4);               % roll command
    p(33)    = 100 * us(3);        % thrust %
    if numel(trg) >= 10            % full state vector
        p(34:39) = trg(5:10);
    elseif numel(trg) >= 3         % position only
        p(34:36) = trg(1:3);
    end

    while toc(B.t0) < t            % real-time pacing
        java.lang.Thread.sleep(5);
    end
    send(B, p);
    B.last = p;
end

function [v, B] = readTargetState(B)
    if ~isempty(B.trgSpec)
        v = readPort(B.trgSpec.blk, B.trgSpec.dir, B.trgSpec.port);
        return;
    end
    % target_pos_log is a ToWorkspace sink (SampleTime 0.02 s) whose runtime object
    % Simulink removes via block reduction. Read the live X_trg signal instead.
    candidates = {
        [B.mdl '/Trajectory Manager/MATLAB Function/ SFunction '], 'out', 3;
        [B.mdl '/Controller & LESOs/Controller v2/ SFunction '],     'in',  3;
        [B.mdl '/target_pos_log'],                                  'in',  1;
    };
    lastErr = '';
    for k = 1:size(candidates, 1)
        blk = candidates{k, 1};
        dir = candidates{k, 2};
        prt = candidates{k, 3};
        try
            v = readPort(blk, dir, prt);
            B.trgSpec = struct('blk', blk, 'dir', dir, 'port', prt);
            return;
        catch ME
            lastErr = ME.message;
        end
    end
    error('SimulinkUI_Runner:noTarget', ...
        'Could not read target state X_trg from any candidate block. Last error: %s', lastErr);
end

function v = readPort(blk, dir, i)
    rto = get_param(blk, 'RuntimeObject');
    if isempty(rto)
        error('SimulinkUI_Runner:noRuntime', 'No runtime data for block %s', blk);
    end
    if strcmp(dir, 'in')
        raw = rto.InputPort(i).Data;
    else
        raw = rto.OutputPort(i).Data;
    end
    if isstruct(raw)
        error('SimulinkUI_Runner:busPort', 'Block %s %s port %d is a bus struct; expected numeric vector.', blk, dir, i);
    end
    v = double(raw(:));
end

function send(B, p)
    bytes = typecast(single(reshape(p, 1, 39)), 'int8');
    B.pkt.setData(bytes, 0, 156);
    B.tx.send(B.pkt);
end

function cmd = readCommand(rx, buf)
    cmd = '';
    buf.clear();
    if isempty(rx.receive(buf)), return; end
    buf.flip();
    n = buf.remaining();
    if n == 0, return; end
    bytes = zeros(1, n, 'int8');
    for k = 1:n, bytes(k) = buf.get(); end
    cmd = lower(strtrim(char(typecast(bytes, 'uint8'))));
end

function safeClose(obj)
    if isempty(obj), return; end
    try
        obj.close();
    catch
    end
end

function restorePath(dirPath, added)
    if added
        try
            rmpath(dirPath);
        catch
        end
    end
end

function restoreModel(mdl, names, old, dirty)
    if ~bdIsLoaded(mdl), return; end
    try
        for k = 1:numel(names)
            set_param(mdl, names{k}, old{k});
        end
        set_param(mdl, 'Dirty', dirty);
    catch
    end
end
