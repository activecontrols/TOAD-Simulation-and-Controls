function varargout = AutosequenceParser(action, varargin)
% AUTOSEQUENCEPARSER Deterministic T+ autosequencer for TOAD LiveSim.
% Mirrors the packed binary wire protocol in UI/include/autoseq_protocol.h
% so it can be transpiled directly to C++ for STM32 flight firmware.
%
% Actions:
%   Seq = AutosequenceParser('init')
%   [Seq, ok] = AutosequenceParser('load', Seq, rawBytes)
%   Seq = AutosequenceParser('ctrl', Seq, rawBytes)
%   [Seq, LinkStates] = AutosequenceParser('tick', Seq, dt, sensorVec, LinkStates, System)
%   statusBytes = AutosequenceParser('pack_status', Seq)
%   locked = AutosequenceParser('is_locked', Seq)
%   crc = AutosequenceParser('crc16', byteVec)

    switch lower(action)
        case 'init'
            varargout{1} = initSeqState();
        case 'load'
            [varargout{1}, varargout{2}] = loadSequencePacket(varargin{1}, varargin{2});
        case 'ctrl'
            varargout{1} = handleControlPacket(varargin{1}, varargin{2});
        case 'tick'
            [varargout{1}, varargout{2}] = tickAutosequence(varargin{1}, varargin{2}, varargin{3}, varargin{4}, varargin{5});
        case 'pack_status'
            varargout{1} = packStatusBytes(varargin{1});
        case 'is_locked'
            s = varargin{1}.state;
            varargout{1} = (s == 3) || (s == 5); % RUNNING or ABORTING
        case 'crc16'
            varargout{1} = computeCrc16(varargin{1});
        otherwise
            error('AutosequenceParser: Unknown action "%s"', action);
    end
end

%% --- State Constants ---
% States:   0=IDLE, 1=LOADED, 2=ARMED, 3=RUNNING, 4=COMPLETE, 5=ABORTING, 6=ABORTED
% Opcodes:  0=SET_VALVE, 1=SET_THROTTLE, 2=SET_SPARK, 3=CHECK_COND
% CtrlCmds: 0=DISARM, 1=ARM, 2=START, 3=ABORT, 4=RESET
% AbortRsn: 0=NONE, 1=OPERATOR, 2=CHECK_FAIL, 3=REDLINE

function Seq = initSeqState()
    Seq = struct( ...
        'state',             uint8(0), ...
        'current_step',      uint8(0), ...
        'num_steps',         uint8(0), ...
        'num_redlines',      uint8(0), ...
        'abort_reason',      uint8(0), ...
        'abort_trigger_idx', uint8(0), ...
        'spark_active',      false, ...
        'loaded_seq_crc',    uint16(0), ...
        'seq_elapsed_s',     0.0, ...
        'abort_elapsed_s',   0.0, ...
        'abort_stage',       uint8(0), ...
        'steps',             struct([]), ...
        'redlines',          struct([]), ...
        'redline_timers',    zeros(12, 1) );
end

%% --- Decode MSG_SEQ_UPLOAD Packet ---
function [Seq, ok] = loadSequencePacket(Seq, rawBytes)
    ok = false;
    raw = uint8(rawBytes(:).');
    if numel(raw) < 8
        return;
    end
    % Reject upload while actively running or aborting
    if Seq.state == 3 || Seq.state == 5
        return;
    end

    magic = typecast(raw(1:2), 'uint16');
    msgType = raw(3);
    if magic ~= uint16(hex2dec('A55A')) || msgType ~= uint8(1)
        return;
    end

    nSteps    = double(raw(4));
    nRedlines = double(raw(5));
    rxCrc     = typecast(raw(7:8), 'uint16');

    if nSteps == 0 || nSteps > 48 || nRedlines > 12
        return;
    end

    expectedLen = 8 + 12 * nSteps + 12 * nRedlines;
    if numel(raw) ~= expectedLen
        return;
    end

    payload = raw(9:end);
    calcCrc = computeCrc16(payload);
    if calcCrc ~= rxCrc
        fprintf('[Autoseq] Upload CRC mismatch: rx=0x%04X calc=0x%04X\n', rxCrc, calcCrc);
        return;
    end

    % Parse steps (12 bytes each: t_ms[u32], opcode[u8], target[u8], param_u8[u8], pad[u8], val1[f32])
    steps = repmat(struct('t_s', 0.0, 'opcode', uint8(0), 'target', uint8(0), ...
                          'param_u8', uint8(0), 'val1', 0.0), nSteps, 1);
    off = 9;
    for k = 1:nSteps
        b = raw(off : off + 11);
        steps(k).t_s      = double(typecast(b(1:4),  'uint32')) * 1e-3;
        steps(k).opcode   = b(5);
        steps(k).target   = b(6);
        steps(k).param_u8 = b(7);
        steps(k).val1     = double(typecast(b(9:12), 'single'));
        off = off + 12;
    end

    % Sort steps stably by T+ timestamp
    [~, order] = sort([steps.t_s]);
    steps = steps(order);

    % Parse redlines (12 bytes each)
    redlines = repmat(struct('channel_idx', uint8(0), 'op', uint8(0), 'persist_s', 0.0, 'limit', 0.0), nRedlines, 1);
    for k = 1:nRedlines
        b = raw(off : off + 11);
        redlines(k).channel_idx = b(1);
        redlines(k).op          = b(2);
        redlines(k).persist_s   = double(typecast(b(3:4), 'uint16')) * 1e-3;
        redlines(k).limit       = double(typecast(b(5:8), 'single'));
        off = off + 12;
    end

    Seq.steps             = steps;
    Seq.redlines          = redlines;
    Seq.num_steps         = uint8(nSteps);
    Seq.num_redlines      = uint8(nRedlines);
    Seq.loaded_seq_crc    = calcCrc;
    Seq.state             = uint8(1); % LOADED
    Seq.current_step      = uint8(0);
    Seq.abort_reason      = uint8(0);
    Seq.abort_trigger_idx = uint8(0);
    Seq.seq_elapsed_s     = 0.0;
    Seq.abort_elapsed_s   = 0.0;
    Seq.abort_stage       = uint8(0);
    Seq.spark_active      = false;
    Seq.redline_timers(:) = 0.0;

    ok = true;
    fprintf('[Autoseq] Loaded %d steps, %d redlines (CRC=0x%04X)\n', nSteps, nRedlines, calcCrc);
end

%% --- Handle MSG_SEQ_CTRL Packet ---
function Seq = handleControlPacket(Seq, rawBytes)
    raw = uint8(rawBytes(:).');
    if numel(raw) < 8
        return;
    end
    magic = typecast(raw(1:2), 'uint16');
    msgType = raw(3);
    if magic ~= uint16(hex2dec('A55A')) || msgType ~= uint8(2)
        return;
    end

    cmd         = raw(4);
    expectedCrc = typecast(raw(5:6), 'uint16');

    switch cmd
        case 0 % DISARM
            if Seq.state == 2
                Seq.state = uint8(1); % LOADED
                fprintf('[Autoseq] Disarmed.\n');
            end
        case 1 % ARM
            if (Seq.state == 1 || Seq.state == 4 || Seq.state == 6) && ...
               Seq.num_steps > 0 && (expectedCrc == 0 || expectedCrc == Seq.loaded_seq_crc)
                Seq.state             = uint8(2); % ARMED
                Seq.current_step      = uint8(0);
                Seq.abort_reason      = uint8(0);
                Seq.abort_trigger_idx = uint8(0);
                Seq.seq_elapsed_s     = 0.0;
                Seq.abort_elapsed_s   = 0.0;
                Seq.redline_timers(:) = 0.0;
                fprintf('[Autoseq] ARMED (CRC=0x%04X).\n', Seq.loaded_seq_crc);
            end
        case 2 % START
            if Seq.state == 2 && Seq.num_steps > 0 && ...
               (expectedCrc == 0 || expectedCrc == Seq.loaded_seq_crc)
                Seq.state             = uint8(3); % RUNNING
                Seq.current_step      = uint8(0);
                Seq.seq_elapsed_s     = 0.0;
                Seq.redline_timers(:) = 0.0;
                fprintf('[Autoseq] RUNNING (%d steps).\n', Seq.num_steps);
            end
        case 3 % ABORT (always armed from any state!)
            if Seq.state ~= 5 % Do not restart an already-running abort
                Seq = triggerAbort(Seq, uint8(1), uint8(0));
            end
        case 4 % RESET to LOADED/IDLE (only allowed once not actively RUNNING/ABORTING)
            if Seq.state == 4 || Seq.state == 6 || Seq.state == 2
                Seq.abort_reason      = uint8(0);
                Seq.abort_trigger_idx = uint8(0);
                Seq.seq_elapsed_s     = 0.0;
                Seq.abort_elapsed_s   = 0.0;
                Seq.spark_active      = false;
                if Seq.num_steps > 0
                    Seq.state = uint8(1); % LOADED
                else
                    Seq.state = uint8(0); % IDLE
                end
                fprintf('[Autoseq] Reset to %s.\n', ternaryStr(Seq.num_steps > 0, 'LOADED', 'IDLE'));
            end
    end
end

%% --- Main 100 Hz Deterministic Tick ---
function [Seq, LinkStates] = tickAutosequence(Seq, dt, sensorVec, LinkStates, System)
    if Seq.state == 5 % ABORTING
        [Seq, LinkStates] = stepAbortSequence(Seq, dt, LinkStates);
        return;
    end

    if Seq.state ~= 3 % Not RUNNING
        return;
    end

    % 1. Evaluate global redlines every tick
    for r = 1:double(Seq.num_redlines)
        rl = Seq.redlines(r);
        idx = double(rl.channel_idx) + 1;
        if idx >= 1 && idx <= numel(sensorVec)
            val = sensorVec(idx);
            tripped = (rl.op == 0 && val >= rl.limit) || (rl.op == 1 && val <= rl.limit);
            if tripped
                Seq.redline_timers(r) = Seq.redline_timers(r) + dt;
                if Seq.redline_timers(r) >= rl.persist_s - 1e-6
                    Seq = triggerAbort(Seq, uint8(3), uint8(r - 1));
                    [Seq, LinkStates] = stepAbortSequence(Seq, dt, LinkStates);
                    return;
                end
            else
                Seq.redline_timers(r) = 0.0;
            end
        end
    end

    % 2. Execute all deterministic steps due at current T+ clock
    while double(Seq.current_step) < double(Seq.num_steps)
        sIdx = double(Seq.current_step) + 1;
        st   = Seq.steps(sIdx);

        if Seq.seq_elapsed_s + 1e-6 < st.t_s
            break;
        end

        switch st.opcode
            case 0 % SET_VALVE
                LinkStates = setValveByBit(LinkStates, double(st.target), double(st.param_u8 > 0), System);
                Seq.current_step = uint8(sIdx);

            case 1 % SET_THROTTLE (instantaneous; target 0=BV_O2_04, 1=BV_FU_04)
                tgt = max(0.0, min(1.0, st.val1 / 100.0));
                if st.target == 0
                    LinkStates.BV_O2_04 = tgt;
                elseif st.target == 1
                    LinkStates.BV_FU_04 = tgt;
                end
                Seq.current_step = uint8(sIdx);

            case 2 % SET_SPARK
                Seq.spark_active = (st.param_u8 > 0);
                LinkStates.IGN   = double(Seq.spark_active);
                Seq.current_step = uint8(sIdx);

            case 3 % CHECK_COND (instant deterministic gate at T+; abort if false)
                chIdx = double(st.target) + 1;
                okCond = false;
                if chIdx >= 1 && chIdx <= numel(sensorVec)
                    val = sensorVec(chIdx);
                    okCond = (st.param_u8 == 0 && val >= st.val1) || (st.param_u8 == 1 && val <= st.val1);
                end
                if ~okCond
                    Seq = triggerAbort(Seq, uint8(2), uint8(sIdx - 1));
                    [Seq, LinkStates] = stepAbortSequence(Seq, dt, LinkStates);
                    return;
                end
                Seq.current_step = uint8(sIdx);

            otherwise
                Seq.current_step = uint8(sIdx);
        end
    end

    % Keep IGN explicitly driven while running
    LinkStates.IGN = double(Seq.spark_active);

    if double(Seq.current_step) >= double(Seq.num_steps)
        Seq.state = uint8(4); % COMPLETE
        fprintf('[Autoseq] COMPLETE at T+%.2f s.\n', Seq.seq_elapsed_s);
        return;
    end

    Seq.seq_elapsed_s = Seq.seq_elapsed_s + dt;
end

%% --- Built-In Vehicle-Only Onboard Abort Sequence ---
% Safe cut -> 2.5 s purge -> close purges & press ISO, depress propellant tanks (COPV BV-N2-01 stays CLOSED)
function Seq = triggerAbort(Seq, reason, trigIdx)
    Seq.state             = uint8(5); % ABORTING
    Seq.abort_reason      = reason;
    Seq.abort_trigger_idx = trigIdx;
    Seq.abort_elapsed_s   = 0.0;
    Seq.abort_stage       = uint8(0);
    Seq.spark_active      = false;
    reasons = {'NONE', 'OPERATOR', 'CHECK_FAIL', 'REDLINE'};
    rStr = reasons{min(double(reason) + 1, numel(reasons))};
    fprintf('[Autoseq] *** ABORT TRIGGERED (%s, idx=%d) ***\n', rStr, trigIdx);
end

function [Seq, LinkStates] = stepAbortSequence(Seq, dt, LinkStates)
    % Stage 0 (t = 0.00 s): Immediate cut — Spark OFF, Throttles 0%, DART close, Main ISOs close
    if Seq.abort_stage == 0
        Seq.spark_active      = false;
        LinkStates.IGN        = 0.0;
        LinkStates.BV_O2_04   = 0.0;
        LinkStates.BV_FU_04   = 0.0;
        LinkStates.SV_DART_OX = 0.0;
        LinkStates.SV_DART_FU = 0.0;
        LinkStates.BV_O2_03   = 0.0;
        LinkStates.BV_FU_03   = 0.0;
        Seq.abort_stage       = uint8(1);
    end

    % Stage 1 (t >= 0.05 s): Open run & igniter purges
    if Seq.abort_stage == 1 && Seq.abort_elapsed_s >= 0.05 - 1e-6
        LinkStates.SV_N2_05 = 1.0;
        LinkStates.SV_N2_06 = 1.0;
        LinkStates.SV_N2_07 = 1.0;
        Seq.abort_stage     = uint8(2);
    end

    % Stage 2 (t >= 2.55 s, after 2.5 s purge): Close purges & press ISO, open propellant tank vents
    % COPV vent BV_N2_01 stays CLOSED; GSE valves untouched.
    if Seq.abort_stage == 2 && Seq.abort_elapsed_s >= 2.55 - 1e-6
        LinkStates.SV_N2_05 = 0.0;
        LinkStates.SV_N2_06 = 0.0;
        LinkStates.SV_N2_07 = 0.0;
        LinkStates.BV_N2_02 = 0.0;
        LinkStates.BV_O2_01 = 1.0;
        LinkStates.BV_FU_01 = 1.0;
        Seq.abort_stage     = uint8(3);
        Seq.state           = uint8(6); % ABORTED (safe state)
        fprintf('[Autoseq] Abort sequence finished -> ABORTED (safe state).\n');
        return;
    end

    LinkStates.IGN = 0.0;
    Seq.abort_elapsed_s = Seq.abort_elapsed_s + dt;
end

%% --- Pack 16-Byte autoseq_status_t for UDP Telemetry ---
function statusBytes = packStatusBytes(Seq)
    flags = uint8(Seq.spark_active);
    statusBytes = [ ...
        uint8(Seq.state), ...
        uint8(Seq.current_step), ...
        uint8(Seq.num_steps), ...
        uint8(Seq.abort_reason), ...
        uint8(Seq.abort_trigger_idx), ...
        flags, ...
        typecast(uint16(Seq.loaded_seq_crc), 'uint8'), ...
        typecast(single(Seq.seq_elapsed_s), 'uint8'), ...
        typecast(single(Seq.abort_elapsed_s), 'uint8') ];
end

%% --- Set Single Valve by Canonical Bit Position ---
function LinkStates = setValveByBit(LinkStates, bitIdx, val, System)
    bitMap = {
        0,  'SV_N2_01';     1,  'SV_N2_02';     2,  'SV_N2_03';     3,  'SV_N2_04';
        4,  'SV_N2_05';     5,  'SV_N2_06';     6,  'SV_N2_07';     7,  'SV_DART_OX';
        8,  'SV_DART_FU';   9,  'BV_N2_01';     10, 'BV_N2_02';     11, 'BV_O2_01';
        12, 'BV_O2_02';     13, 'BV_O2_03';     14, 'BV_FU_01';     15, 'BV_FU_03';
        18, 'GSE_BV_N2_01'; 19, 'GSE_BV_N2_02'; 21, 'GSE_MV_N2_01';
        22, 'GSE_BV_O2_01'; 23, 'GSE_BV_O2_02';
    };

    if bitIdx == 20
        qdConn = double(val <= 0.5);
        if isfield(System.Links, 'QD_N2_01'),    LinkStates.QD_N2_01    = qdConn; end
        if isfield(System.Links, 'QD_O2_01'),    LinkStates.QD_O2_01    = qdConn; end
        if isfield(System.Links, 'LOX_QD_Vent'), LinkStates.LOX_QD_Vent = double(val > 0.5); end
        return;
    end

    for k = 1:size(bitMap, 1)
        if bitMap{k, 1} == bitIdx
            fn = bitMap{k, 2};
            if isfield(System.Links, fn)
                LinkStates.(fn) = val;
            end
            return;
        end
    end
end

%% --- CRC-16/CCITT-FALSE (Poly 0x1021, Init 0xFFFF) ---
function crc = computeCrc16(data)
    crc = uint16(hex2dec('FFFF'));
    bytes = uint8(data(:));
    for i = 1:numel(bytes)
        crc = bitxor(crc, bitshift(uint16(bytes(i)), 8));
        for b = 1:8
            if bitand(crc, uint16(hex2dec('8000'))) ~= 0
                crc = bitxor(bitshift(crc, 1), uint16(hex2dec('1021')));
            else
                crc = bitshift(crc, 1);
            end
        end
    end
end

function s = ternaryStr(cond, a, b)
    if cond, s = a; else, s = b; end
end
