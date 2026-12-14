function [State, FlowRates, System] = StepSimulation(State, dt, System, LinkStates)

%% Physics Solver
% Full, Universal, Fluids Network solver using the Links & Nodes definition setup.
% Entirely vectorized, using internal energy and mass accounting for
% everything. Stratified tanks, C++ compileable. Can run pre-planned
% autosequences or live control loops.
%
% Pablo Plata

    if nargin < 4, LinkStates = []; end

    %% Synchronize System Links & Nodes to Flat Arrays
    [Nodes, Links, LinkMap, PortMap, NodeNames, LinkNames, ValidNodeNames, ValidLinkNames, System] = unpackSystemTopology(System, State);
    N_N = numel(Nodes);
    N_L = numel(Links);

    %% Vectorized Actuator Dynamics
    if ~isempty(LinkStates)
        Links = applyActuatorCommands(Links, LinkNames, LinkStates, dt);
    end

    % Update active Cv = MaxCv * State for all links
    for j = 1:N_L
        if isfield(Links(j), 'MaxCv') && Links(j).MaxCv > 0
            st = 1.0;
            if isfield(Links(j), 'State'), st = Links(j).State; end
            Links(j).Cv = Links(j).MaxCv * st;
        end
    end

    %% Pre-Solve Incompressible Liquid Line Pressures (Gauss-Seidel Kirchhoff)
    % Balances multi-node liquid feed branches BEFORE link flows are evaluated,
    % eliminating dead-end opening mass slugs and dt-dependent Jacobi lag.
    [Nodes, isLiquidLine] = solveLiquidLinePressures(Nodes, Links, LinkMap, PortMap);

    %% Extract Thermodynamic States for All Links
    UpProps   = repmat(struct('P', 0, 'T', 293.15, 'rho', 1.18, 'gamma', 1.4, 'h', 0, 'u', 0, 'm', 0), N_L, 1);
    DownProps = UpProps;
    P_up      = zeros(N_L, 1);
    P_down    = zeros(N_L, 1);

    for j = 1:N_L
        u_idx = LinkMap(j, 1);
        d_idx = LinkMap(j, 2);
        u_port = PortMap(j, 1);
        d_port = PortMap(j, 2);

        % Fetch Upstream node/port state
        [P_up(j), UpProps(j)] = extractPortState(Nodes(u_idx), u_port);

        % Fetch Downstream node/port state
        [P_down(j), DownProps(j)] = extractPortState(Nodes(d_idx), d_port);
    end

    %% Vectorized Link Flow & Heat Transfer Evaluation
    % Evals heat transfer between nodes & flow between nodes
    [mdot_links, isChoked_links, flowDir_links, Qdot_links] = CalculateLinkFlow(...
        Links, P_up, P_down, UpProps, DownProps, dt);

    %% Outflow Mass Limiter
    % Prevents compressible/draining nodes from losing >50% of available mass in dt.
    % Incompressible liquid-dominated Line nodes (already Kirchhoff-balanced) are exempt.
    mdot_links = applyFlowLimiter(mdot_links, Links, LinkMap, PortMap, Nodes, dt, isLiquidLine);

    %% Vectorized Flux Accumulation over Single Unified LinkMap
    % Convention for signs:
    % Flow positive: Up -> Down
    % Flow negative: Down -> Up
    mdot_pos = max(mdot_links, 0.0);
    mdot_neg = max(-mdot_links, 0.0);

    h_up_vec   = [UpProps.h]';
    h_down_vec = [DownProps.h]';

    % Enthalpy and heat transfer
    Q_pos = max(Qdot_links, 0.0);
    Q_neg = max(-Qdot_links, 0.0);

    E_pos = mdot_pos .* h_up_vec   + Q_pos;
    E_neg = mdot_neg .* h_down_vec + Q_neg;

    % Accumulate fluxes per node
    u_nodes = LinkMap(:, 1);
    d_nodes = LinkMap(:, 2);

    dm_in_node  = accumarray(d_nodes, mdot_pos, [N_N, 1]) + accumarray(u_nodes, mdot_neg, [N_N, 1]);
    dm_out_node = accumarray(u_nodes, mdot_pos, [N_N, 1]) + accumarray(d_nodes, mdot_neg, [N_N, 1]);
    dE_in_node  = accumarray(d_nodes, E_pos,    [N_N, 1]) + accumarray(u_nodes, E_neg,    [N_N, 1]);
    dE_out_node = accumarray(u_nodes, E_pos,    [N_N, 1]) + accumarray(d_nodes, E_neg,    [N_N, 1]);

    % Separate port accumulation for TwoZoneTanks (Port 1 = Ullage, Port 2 = Liquid)
    % Needed for stratified tanks
    [dm_in_ull, dm_out_ull, dE_in_ull, dE_out_ull, ...
     dm_in_liq, dm_out_liq, dE_in_liq, dE_out_liq] = accumulateTwoZonePortFluxes(...
        LinkMap, PortMap, mdot_pos, mdot_neg, E_pos, E_neg, N_N);

    %% Discrete (m, U) Conservation Stepping for All Nodes
    for i = 1:N_N
        % Boundary node (fixed P, T)
        if isfield(Nodes(i), 'Fixed') && Nodes(i).Fixed
            continue;
        end

        nodeType = lower(Nodes(i).Type);

        %% Switch between gas nodes, tanks, lines, combustors
        switch nodeType
            case {'gas', 'controlvolume'}
                % Single-phase compressible gas control volume
                dm = (dm_in_node(i) - dm_out_node(i)) * dt;
                dE = (dE_in_node(i) - dE_out_node(i)) * dt;

                q_node = 0.0;
                if isfield(State, 'Q_nodes') && isfield(State.Q_nodes, NodeNames{i})
                    q_node = State.Q_nodes.(NodeNames{i});
                end
                m_new = max(1e-5, Nodes(i).m + dm);
                U_new = Nodes(i).U + dE + q_node;
                rho_new = m_new / Nodes(i).V;
                u_new   = U_new / m_new;

                props = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_new, rho_new);
                Nodes(i).m   = m_new;
                Nodes(i).U   = U_new;
                Nodes(i).u   = u_new;
                Nodes(i).rho = rho_new;
                Nodes(i).P   = props.P;
                Nodes(i).T   = props.T;
                Nodes(i).h   = props.h;
                Nodes(i).gamma = props.gamma;

            case 'twozonetank'
                % Stratified tank with Ullage gas and Liquid zones
                % Ullage zone (gas)
                dm_u = (dm_in_ull(i) - dm_out_ull(i)) * dt;
                dE_u = (dE_in_ull(i) - dE_out_ull(i)) * dt;
                m_ull_new = max(1e-4, Nodes(i).Ullage.m + dm_u);
                U_ull_new = Nodes(i).Ullage.U + dE_u;

                % Liquid zone (propellant)
                dm_l = (dm_in_liq(i) - dm_out_liq(i)) * dt;
                dE_l = (dE_in_liq(i) - dE_out_liq(i)) * dt;
                m_liq_new = max(0.0, Nodes(i).Liquid.m + dm_l);
                U_liq_new = Nodes(i).Liquid.U + dE_l;

                % Liquid volume and remaining gas volume
                ref_rho = 1000.0;
                if isfield(Nodes(i).Liquid, 'rho') && Nodes(i).Liquid.rho > 100
                    ref_rho = Nodes(i).Liquid.rho;
                end
                V_liq_new = m_liq_new / ref_rho;
                V_ull_new = max(Nodes(i).V - V_liq_new, 1e-5);

                % Boundary work handling for varying-volume tank control volumes
                if isfield(Nodes(i), 'Ullage') && isfield(Nodes(i), 'Liquid')
                    dV_ull = V_ull_new - Nodes(i).Ullage.V;
                    dV_liq = V_liq_new - Nodes(i).Liquid.V;
                    U_ull_new = U_ull_new - Nodes(i).P * dV_ull;
                    U_liq_new = U_liq_new - Nodes(i).P * dV_liq;
                end

                % Thermal network energy coupling
                if isfield(State, 'Q_nodes')
                    fn_u = [NodeNames{i}, '_ull'];
                    fn_l = [NodeNames{i}, '_liq'];
                    if isfield(State.Q_nodes, fn_u), U_ull_new = U_ull_new + State.Q_nodes.(fn_u); end
                    if isfield(State.Q_nodes, fn_l), U_liq_new = U_liq_new + State.Q_nodes.(fn_l); end
                end

                % Liquid state evaluation (after boundary work and heat transfer)
                u_liq_new = U_liq_new / max(m_liq_new, 1e-4);
                props_liq = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_liq_new, ref_rho);

                % Ullage gas state
                rho_ull_new = m_ull_new / V_ull_new;
                u_ull_new   = U_ull_new / m_ull_new;
                ullFluid = 'Nitrogen';
                if isfield(Nodes(i).Ullage, 'Fluid'), ullFluid = Nodes(i).Ullage.Fluid; end
                props_ull = FluidProperties(ullFluid, 'From_u_rho', u_ull_new, rho_ull_new);

                P_tank = props_ull.P;
                Nodes(i).P = P_tank;

                % Update Ullage sub-struct
                Nodes(i).Ullage.m   = m_ull_new;
                Nodes(i).Ullage.U   = U_ull_new;
                Nodes(i).Ullage.V   = V_ull_new;
                Nodes(i).Ullage.P   = P_tank;
                Nodes(i).Ullage.T   = props_ull.T;
                Nodes(i).Ullage.rho = rho_ull_new;
                Nodes(i).Ullage.u   = u_ull_new;
                Nodes(i).Ullage.h   = props_ull.h;

                % Update Liquid sub-struct
                Nodes(i).Liquid.m   = m_liq_new;
                Nodes(i).Liquid.U   = U_liq_new;
                Nodes(i).Liquid.V   = V_liq_new;
                Nodes(i).Liquid.P   = P_tank;
                Nodes(i).Liquid.T   = props_liq.T;
                Nodes(i).Liquid.rho = props_liq.rho;
                Nodes(i).Liquid.u   = u_liq_new;
                Nodes(i).Liquid.h   = u_liq_new + P_tank / max(props_liq.rho, 100.0);

            case {'line', 'liquidline'}
                % Universal Control Volume Line
                dm_out = dm_out_node(i);
                dE_in  = dE_in_node(i);
                dE_out = dE_out_node(i);

                % Reference liquid density
                rho_l_ref = getLineLiquidRefRho(Nodes(i).Fluid);

                % Sub-mass tracking (Liquid vs Gas)
                if ~isfield(Nodes(i), 'm_liq') || isempty(Nodes(i).m_liq) || ...
                   (Nodes(i).m_liq == 0.0 && (~isfield(Nodes(i), 'm_gas') || isempty(Nodes(i).m_gas) || Nodes(i).m_gas == 0.0) && Nodes(i).m > 0.0)
                    if strcmpi(Nodes(i).Fluid, 'nitrogen') || Nodes(i).rho < 600.0
                        Nodes(i).m_liq = 0.0;
                        Nodes(i).m_gas = Nodes(i).m;
                    else
                        Nodes(i).m_liq = Nodes(i).m;
                        Nodes(i).m_gas = 1e-5;
                    end
                end

                % Incoming flows: distinguish gas purge from liquid flow (forward & reverse)
                inLinks = find(LinkMap(:, 2) == i);
                outLinks = find(LinkMap(:, 1) == i);
                dm_gas_in = 0.0;
                dm_liq_in = 0.0;
                P_in_src_max = 101325.0;
                for k = 1:numel(inLinks)
                    l_idx = inLinks(k);
                    md = mdot_pos(l_idx);
                    if md > 1e-8
                        P_in_src_max = max(P_in_src_max, P_up(l_idx));
                        if UpProps(l_idx).rho < 600.0
                            dm_gas_in = dm_gas_in + md * dt;
                        else
                            dm_liq_in = dm_liq_in + md * dt;
                        end
                    end
                end
                for k = 1:numel(outLinks)
                    l_idx = outLinks(k);
                    md = mdot_neg(l_idx);
                    if md > 1e-8
                        P_in_src_max = max(P_in_src_max, P_down(l_idx));
                        if DownProps(l_idx).rho < 600.0
                            dm_gas_in = dm_gas_in + md * dt;
                        else
                            dm_liq_in = dm_liq_in + md * dt;
                        end
                    end
                end

                % Outgoing flow: liquid leaves first, then gas
                dm_tot_out = dm_out * dt;
                if Nodes(i).m_liq > 1e-4
                    dm_liq_out = min(Nodes(i).m_liq, dm_tot_out);
                    dm_gas_out = dm_tot_out - dm_liq_out;
                else
                    dm_liq_out = 0.0;
                    dm_gas_out = dm_tot_out;
                end

                m_liq_new = max(0.0, Nodes(i).m_liq + dm_liq_in - dm_liq_out);
                m_gas_new = max(1e-5, Nodes(i).m_gas + dm_gas_in - dm_gas_out);
                m_tot_new = m_liq_new + m_gas_new;

                U_new = Nodes(i).U + (dE_in - dE_out) * dt;
                u_new = U_new / m_tot_new;

                % Liquid volume and gas volume
                V_liq = m_liq_new / rho_l_ref;
                V_gas = max(1e-7, Nodes(i).V - V_liq);

                % State evaluation based on phase state
                if m_liq_new < 1e-3
                    % Pure gas line (purged or N2 line)
                    props = FluidProperties('Nitrogen', 'From_u_rho', u_new, m_gas_new / Nodes(i).V);
                    P_line = props.P;
                    T_line = props.T;
                    rho_bulk = m_gas_new / Nodes(i).V;
                    gamma_line = props.gamma;
                elseif dm_gas_in > 1e-8 || m_gas_new > 1e-3
                    % Active gas purge displacing liquid (passivity-bounded by max upstream source P)
                    R_gas = 296.8;
                    T_gas = max(90.0, min(350.0, Nodes(i).T));
                    P_line = (m_gas_new * R_gas * T_gas) / V_gas;
                    P_cap = min(5e7, max(P_in_src_max, Nodes(i).P));
                    P_line = max(101325.0, min(P_cap, P_line));
                    rho_bulk = m_tot_new / Nodes(i).V;
                    T_line = T_gas;
                    gamma_line = 1.4;
                else
                    % Liquid-dominated line: pressure already converged by Gauss-Seidel
                    % Kirchhoff pre-solve prior to CalculateLinkFlow
                    P_line = max(101325.0, min(5e7, Nodes(i).P));
                    m_liq_new = rho_l_ref * Nodes(i).V;
                    m_tot_new = m_liq_new + m_gas_new;
                    U_new     = u_new * m_tot_new;
                    rho_bulk = rho_l_ref;
                    T_line = Nodes(i).T;
                    gamma_line = 1.15;
                end

                Nodes(i).m_liq = m_liq_new;
                Nodes(i).m_gas = m_gas_new;
                Nodes(i).m     = m_tot_new;
                Nodes(i).U     = U_new;
                Nodes(i).u     = u_new;
                Nodes(i).rho   = rho_bulk;
                Nodes(i).P     = P_line;
                Nodes(i).T     = T_line;
                Nodes(i).h     = u_new + P_line / rho_bulk;
                Nodes(i).gamma = gamma_line;

            case 'combustor'
                % Pluggable combustion chamber node
                % Identify all incoming links to this combustor
                inLinks = find(LinkMap(:, 2) == i);
                Inflow = struct('mdot_ox', 0.0, 'mdot_fu', 0.0, 'mdot_n2', 0.0, ...
                                'h_ox', 0.0, 'h_fu', 0.0, 'h_n2', 0.0);

                for k = 1:numel(inLinks)
                    l_idx = inLinks(k);
                    md = mdot_links(l_idx);
                    if md > 1e-6
                        src_node = Nodes(LinkMap(l_idx, 1));
                        src_fluid = lower(src_node.Fluid);
                        isPurgedLine = (strcmpi(src_node.Type, 'line') || strcmpi(src_node.Type, 'liquidline')) && ...
                                       isfield(src_node, 'm_liq') && src_node.m_liq < 1e-3;
                        if isPurgedLine
                            Inflow.mdot_n2 = Inflow.mdot_n2 + md;
                            Inflow.h_n2    = UpProps(l_idx).h;
                        elseif contains(src_fluid, 'ox') || contains(src_fluid, 'oxygen')
                            Inflow.mdot_ox = Inflow.mdot_ox + md;
                            Inflow.h_ox    = UpProps(l_idx).h;
                        elseif contains(src_fluid, 'fu') || contains(src_fluid, 'ipa') || contains(src_fluid, 'methane')
                            Inflow.mdot_fu = Inflow.mdot_fu + md;
                            Inflow.h_fu    = UpProps(l_idx).h;
                        else
                            Inflow.mdot_n2 = Inflow.mdot_n2 + md;
                            Inflow.h_n2    = UpProps(l_idx).h;
                        end
                    end
                end

                % Identify outgoing nozzle link
                outLinks = find(LinkMap(:, 1) == i);
                Nozzle = struct('A_throat', 1.2810e-3, 'Cd', 0.95, 'P_back', 101325.0);
                nozzle_link_idx = 0;
                for k = 1:numel(outLinks)
                    l_idx = outLinks(k);
                    if isfield(Links(l_idx), 'A') && Links(l_idx).A > 0
                        Nozzle.A_throat = Links(l_idx).A;
                        if isfield(Links(l_idx), 'Cd') && Links(l_idx).Cd > 0
                            Nozzle.Cd = Links(l_idx).Cd;
                        end
                        Nozzle.P_back = P_down(l_idx);
                        nozzle_link_idx = l_idx;
                        break;
                    end
                end

                % Ignition trigger evaluation (exposed IGN port with auto-ignition default)
                IGN = false;
                hasExplicitIGN = false;
                if nargin >= 4 && isstruct(LinkStates) && isfield(LinkStates, 'IGN') && ...
                   ~isempty(LinkStates.IGN) && ~isnan(double(LinkStates.IGN))
                    IGN = (double(LinkStates.IGN) > 0.5);
                    hasExplicitIGN = true;
                elseif isfield(State, 'CmdStates') && isstruct(State.CmdStates) && ...
                       isfield(State.CmdStates, 'IGN') && ~isempty(State.CmdStates.IGN) && ...
                       ~isnan(double(State.CmdStates.IGN))
                    IGN = (double(State.CmdStates.IGN) > 0.5);
                    hasExplicitIGN = true;
                end

                if ~hasExplicitIGN
                    for j_sig = 1:N_L
                        if strcmpi(Links(j_sig).Type, 'signal') && LinkMap(j_sig, 2) == i
                            if Links(j_sig).Cv > 0.5 || Links(j_sig).State > 0.5
                                IGN = true;
                                hasExplicitIGN = true;
                            end
                        end
                    end
                end

                if ~hasExplicitIGN && isfield(Nodes(i), 'SparkActive') && Nodes(i).SparkActive
                    IGN = true;
                    hasExplicitIGN = true;
                end

                if ~hasExplicitIGN
                    % Manual LiveSim default (no explicit IGN port supplied):
                    % auto-ignite iff both propellants are actively flowing
                    IGN = (Inflow.mdot_ox > 0.01) && (Inflow.mdot_fu > 0.01);
                end

                % Advance Combustor via analytical SKIPPER propulsion model
                [Nodes(i), mdot_nozzle, ~] = SKIPPER_Model(Nodes(i), Inflow, Nozzle, dt, IGN);

                % Update nozzle link flow if present
                if nozzle_link_idx > 0
                    mdot_links(nozzle_link_idx) = mdot_nozzle;
                end
        end
    end

    %% Pack Synchronized Output Structs (Backward Compatibility w/ older file setups)
    FlowRates = struct();
    for j = 1:N_L
        fn = ValidLinkNames{j};
        is_therm = isfield(Links(j), 'Type') && strcmpi(Links(j).Type, 'thermal');
        if is_therm
            FlowRates.(fn) = Qdot_links(j);
        else
            FlowRates.(fn) = mdot_links(j);
        end
        Links(j).Flow = mdot_links(j);
        Links(j).Q    = Qdot_links(j);
        Links(j).IsChoked = isChoked_links(j);
        Links(j).FlowDir = flowDir_links(j);
        System.Links.(fn) = Links(j);
        System.Link.State.(fn) = Links(j).State;
    end

    for i = 1:N_N
        fn = ValidNodeNames{i};
        State.Nodes.(fn) = Nodes(i);
    end
    State.NodeArray = Nodes;
    System.NodeArray = Nodes;
    System.LinkArray = Links;
    State.LinkStates = System.Link.State;
    State.Time = State.Time + dt;
end

%% Helper: Gauss-Seidel Kirchhoff Pre-Solve for Incompressible Liquid Line Nodes
function [Nodes, isLiquidLine] = solveLiquidLinePressures(Nodes, Links, LinkMap, PortMap)
    N_N = numel(Nodes);
    isLiquidLine = false(N_N, 1);
    rho_ref_vec  = zeros(N_N, 1);

    % 1. Identify liquid-dominated Line nodes (excluding fixed, pure-gas, and actively purging nodes)
    for i = 1:N_N
        if isfield(Nodes(i), 'Fixed') && Nodes(i).Fixed, continue; end
        nodeType = lower(Nodes(i).Type);
        if ~(strcmp(nodeType, 'line') || strcmp(nodeType, 'liquidline')), continue; end

        % Ensure m_liq / m_gas sub-masses are initialized
        if ~isfield(Nodes(i), 'm_liq') || isempty(Nodes(i).m_liq) || ...
           (Nodes(i).m_liq == 0.0 && (~isfield(Nodes(i), 'm_gas') || isempty(Nodes(i).m_gas) || Nodes(i).m_gas == 0.0) && Nodes(i).m > 0.0)
            if strcmpi(Nodes(i).Fluid, 'nitrogen') || Nodes(i).rho < 600.0
                Nodes(i).m_liq = 0.0;
                Nodes(i).m_gas = Nodes(i).m;
            else
                Nodes(i).m_liq = Nodes(i).m;
                Nodes(i).m_gas = 1e-5;
            end
        end

        if Nodes(i).m_liq < 1e-3 || Nodes(i).m_gas > 1e-3
            continue;
        end

        % Check if an open incoming gas link is driving active purge into node i
        inLinks = find(LinkMap(:, 2) == i);
        hasGasPurge = false;
        for k = 1:numel(inLinks)
            l_idx = inLinks(k);
            L = Links(l_idx);
            if strcmpi(L.Type, 'thermal') || strcmpi(L.Type, 'signal'), continue; end
            hasOpenPath = (isfield(L, 'Cv') && L.Cv > 0) || (isfield(L, 'A') && L.A > 0);
            if ~hasOpenPath, continue; end
            [P_u, rho_u] = getPortPRho(Nodes(LinkMap(l_idx, 1)), PortMap(l_idx, 1));
            if rho_u < 600.0 && P_u > Nodes(i).P
                hasGasPurge = true;
                break;
            end
        end

        if ~hasGasPurge
            isLiquidLine(i) = true;
            rho_ref_vec(i)  = getLineLiquidRefRho(Nodes(i).Fluid);
        end
    end

    liqIdx = find(isLiquidLine);
    if isempty(liqIdx)
        return;
    end

    % 2. Run in-place Gauss-Seidel Kirchhoff sweeps (converges multi-node branches in 1 step)
    N_sweeps = 8;
    for sweep = 1:N_sweeps
        max_dP = 0.0;
        for idx_pos = 1:numel(liqIdx)
            i = liqIdx(idx_pos);
            P_i = Nodes(i).P;
            rho_l_ref = rho_ref_vec(i);
            sum_C_P = 0.0;
            sum_C   = 0.0;

            % Incoming links (Up -> i)
            inLinks = find(LinkMap(:, 2) == i);
            for k = 1:numel(inLinks)
                l_idx = inLinks(k);
                L = Links(l_idx);
                if strcmpi(L.Type, 'thermal') || strcmpi(L.Type, 'signal'), continue; end
                [P_adj, rho_adj] = getPortPRho(Nodes(LinkMap(l_idx, 1)), PortMap(l_idx, 1));
                % Ignore non-driving gas links on liquid branches
                if rho_adj < 600.0, continue; end

                isOneWay = isLinkOneWay(L);
                if isOneWay && (P_adj <= P_i), continue; end

                K_lnk = computeLiquidLinkK(L, rho_adj);
                if K_lnk > 0.0
                    C_lnk = K_lnk / sqrt(max(abs(P_adj - P_i), 100.0));
                    sum_C_P = sum_C_P + C_lnk * P_adj;
                    sum_C   = sum_C   + C_lnk;
                end
            end

            % Outgoing links (i -> Down)
            outLinks = find(LinkMap(:, 1) == i);
            for k = 1:numel(outLinks)
                l_idx = outLinks(k);
                L = Links(l_idx);
                if strcmpi(L.Type, 'thermal') || strcmpi(L.Type, 'signal'), continue; end
                [P_adj, ~] = getPortPRho(Nodes(LinkMap(l_idx, 2)), PortMap(l_idx, 2));

                isOneWay = isLinkOneWay(L);
                if isOneWay && (P_i <= P_adj), continue; end

                K_lnk = computeLiquidLinkK(L, rho_l_ref);
                if K_lnk > 0.0
                    C_lnk = K_lnk / sqrt(max(abs(P_i - P_adj), 100.0));
                    sum_C_P = sum_C_P + C_lnk * P_adj;
                    sum_C   = sum_C   + C_lnk;
                end
            end

            if sum_C > 1e-12
                P_new = max(101325.0, min(5e7, sum_C_P / sum_C));
                max_dP = max(max_dP, abs(P_new - P_i));
                Nodes(i).P = P_new;
            end
        end
        if max_dP < 10.0
            break;
        end
    end
end

function rho_l_ref = getLineLiquidRefRho(fluidName)
    rho_l_ref = 1140.0;
    fl = lower(fluidName);
    if contains(fl, 'ipa') || contains(fl, 'fu')
        rho_l_ref = 786.0;
    end
end

function [P, rho] = getPortPRho(Node, portCode)
    if strcmpi(Node.Type, 'twozonetank')
        if portCode == 1
            P   = Node.Ullage.P;
            rho = Node.Ullage.rho;
        else
            P   = Node.Liquid.P;
            rho = Node.Liquid.rho;
        end
    else
        P   = Node.P;
        rho = Node.rho;
    end
end

function flag = isLinkOneWay(L)
    flag = (isfield(L, 'IsOneWay') && L.IsOneWay) || ...
           (isfield(L, 'Type') && (strcmpi(L.Type, 'check') || strcmpi(L.Type, 'regulator')));
end

function K_lnk = computeLiquidLinkK(L, rho_eff)
    K_lnk = 0.0;
    if isfield(L, 'Type') && strcmpi(L.Type, 'pipe')
        zeta = 20.0;
        if isfield(L, 'Zeta') && L.Zeta > 0, zeta = L.Zeta; end
        ap = 5e-4;
        if isfield(L, 'A') && L.A > 0, ap = L.A; end
        K_lnk = ap * sqrt(2.0 * rho_eff / zeta);
    elseif isfield(L, 'Cv') && ~isempty(L.Cv) && L.Cv > 0
        K_lnk = L.Cv * 2.402e-5 * sqrt(rho_eff);
    elseif isfield(L, 'A') && ~isempty(L.A) && L.A > 0
        cd = 0.70;
        if isfield(L, 'Cd') && ~isempty(L.Cd) && L.Cd > 0, cd = L.Cd; end
        K_lnk = L.A * cd * sqrt(2.0 * rho_eff);
    end
end

%% Helper: Unpack System Topology into Fast Numerical Arrays
function [Nodes, Links, LinkMap, PortMap, NodeNames, LinkNames, ValidNodeNames, ValidLinkNames, System] = unpackSystemTopology(System, State)
    % Extract or build NodeArray
    if isfield(State, 'NodeArray') && ~isempty(State.NodeArray)
        Nodes = State.NodeArray;
        NodeNames = {Nodes.Name};
    elseif isfield(System, 'NodeArray') && ~isempty(System.NodeArray)
        Nodes = System.NodeArray;
        NodeNames = {Nodes.Name};
    elseif isfield(State, 'Nodes') && isstruct(State.Nodes)
        NodeNames = fieldnames(State.Nodes);
        N_N = numel(NodeNames);
        Nodes = repmat(State.Nodes.(NodeNames{1}), N_N, 1);
        for i = 1:N_N
            Nodes(i) = State.Nodes.(NodeNames{i});
            if ~isfield(Nodes(i), 'ID') || isempty(Nodes(i).ID)
                Nodes(i).ID = i;
            end
        end
        System.NodeArray = Nodes;
    else
        NodeNames = fieldnames(System.Nodes);
        N_N = numel(NodeNames);
        Nodes = repmat(System.Nodes.(NodeNames{1}), N_N, 1);
        for i = 1:N_N
            Nodes(i) = System.Nodes.(NodeNames{i});
            if ~isfield(Nodes(i), 'ID') || isempty(Nodes(i).ID)
                Nodes(i).ID = i;
            end
        end
        System.NodeArray = Nodes;
    end

    % Unconditionally synchronize any overrides/changes from State.Nodes (unless DirectNodeArray opt-in)
    useDirect = isfield(System, 'DirectNodeArray') && System.DirectNodeArray && ...
                isfield(State, 'NodeArray') && ~isempty(State.NodeArray);
    if ~useDirect && isfield(State, 'Nodes') && isstruct(State.Nodes)
        for i = 1:numel(Nodes)
            fn = NodeNames{i};
            if isfield(State.Nodes, fn)
                src = State.Nodes.(fn);
                src_f = fieldnames(src);
                for k = 1:numel(src_f)
                    fk = src_f{k};
                    if isfield(Nodes(i), fk)
                        Nodes(i).(fk) = src.(fk);
                    end
                end
            end
        end
    end

    % Extract or build LinkArray
    if isfield(System, 'LinkArray') && ~isempty(System.LinkArray)
        Links = System.LinkArray;
        LinkNames = {Links.Name};
    else
        LinkNames = fieldnames(System.Links);
        N_L = numel(LinkNames);
        Links = repmat(System.Links.(LinkNames{1}), N_L, 1);
        for j = 1:N_L
            Links(j) = System.Links.(LinkNames{j});
            if ~isfield(Links(j), 'ID') || isempty(Links(j).ID)
                Links(j).ID = j;
            end
        end
        System.LinkArray = Links;
    end

    % Cache valid MATLAB struct field names once to avoid per-step makeValidName overhead
    if isfield(System, 'ValidNodeNames') && numel(System.ValidNodeNames) == numel(NodeNames)
        ValidNodeNames = System.ValidNodeNames;
    else
        ValidNodeNames = cellfun(@matlab.lang.makeValidName, NodeNames, 'UniformOutput', false);
        System.ValidNodeNames = ValidNodeNames;
    end
    if isfield(System, 'ValidLinkNames') && numel(System.ValidLinkNames) == numel(LinkNames)
        ValidLinkNames = System.ValidLinkNames;
    else
        ValidLinkNames = cellfun(@matlab.lang.makeValidName, LinkNames, 'UniformOutput', false);
        System.ValidLinkNames = ValidLinkNames;
    end

    % Extract or build LinkMap and PortMap
    if isfield(System, 'LinkMap') && ~isempty(System.LinkMap)
        LinkMap = System.LinkMap;
    else
        N_L = numel(Links);
        LinkMap = zeros(N_L, 2);
        for j = 1:N_L
            u_id = resolveNodeID(Links(j).Up, Nodes, NodeNames);
            d_id = resolveNodeID(Links(j).Down, Nodes, NodeNames);
            LinkMap(j, :) = [u_id, d_id];
        end
        System.LinkMap = LinkMap;
    end

    if isfield(System, 'PortMap') && ~isempty(System.PortMap)
        PortMap = System.PortMap;
    else
        N_L = numel(Links);
        PortMap = zeros(N_L, 2);
        for j = 1:N_L
            u_p = 0;
            if isfield(Links(j), 'UpPort'), u_p = parsePortCode(Links(j).UpPort); end
            d_p = 0;
            if isfield(Links(j), 'DownPort'), d_p = parsePortCode(Links(j).DownPort); end
            PortMap(j, :) = [u_p, d_p];
        end
        System.PortMap = PortMap;
    end
end

%% --- Helper: Resolve Node Identifier to Integer Index ---
function id = resolveNodeID(ref, Nodes, NodeNames)
    if isnumeric(ref)
        id = ref;
    elseif ischar(ref) || isstring(ref)
        id = find(strcmp(NodeNames, ref), 1);
        if isempty(id)
            % Try searching by .Name field inside Nodes
            for k = 1:numel(Nodes)
                if strcmp(Nodes(k).Name, ref)
                    id = k;
                    return;
                end
            end
            error('resolveNodeID: Unknown node reference "%s"', ref);
        end
    else
        id = 1;
    end
end

%% --- Helper: Parse Port Selector (0 = Bulk, 1 = Ullage, 2 = Liquid) ---
function code = parsePortCode(portStr)
    if isnumeric(portStr)
        code = portStr;
    elseif ischar(portStr) || isstring(portStr)
        pLower = lower(strtrim(portStr));
        if strcmp(pLower, 'ullage') || strcmp(pLower, 'gas') || strcmp(pLower, 'top')
            code = 1;
        elseif strcmp(pLower, 'liquid') || strcmp(pLower, 'bottom')
            code = 2;
        else
            code = 0;
        end
    else
        code = 0;
    end
end

%% --- Helper: Extract Port State from a Node ---
function [P, Props] = extractPortState(Node, portCode)
    if strcmpi(Node.Type, 'twozonetank')
        if portCode == 1
            src = Node.Ullage;
        else
            src = Node.Liquid;
        end
    else
        src = Node;
    end
    P = src.P;
    Props.P = src.P;
    Props.T = src.T;
    Props.rho = src.rho;
    Props.gamma = 1.4;
    if isfield(src, 'gamma') && src.gamma > 1.0, Props.gamma = src.gamma; end
    Props.h = src.h;
    Props.u = src.u;
    Props.m = src.m;
end

%% --- Helper: Apply Actuator Commands with Lag Filter ---
function Links = applyActuatorCommands(Links, LinkNames, LinkStates, dt)
    N_L = numel(Links);
    if isstruct(LinkStates) && isscalar(LinkStates)
        fn_cmd = fieldnames(LinkStates);
        for k = 1:numel(fn_cmd)
            raw = fn_cmd{k};
            fn = strrep(raw, '-', '_');
            j = find(strcmp(LinkNames, fn) | strcmp(LinkNames, raw), 1);
            if ~isempty(j)
                val = LinkStates.(raw);
                Links(j) = filterActuatorState(Links(j), val, dt);
            end
        end
    elseif isnumeric(LinkStates)
        nCmd = min(numel(LinkStates), N_L);
        for j = 1:nCmd
            Links(j) = filterActuatorState(Links(j), LinkStates(j), dt);
        end
    end
end

%% --- Helper: Filter Single Actuator Position ---
function L = filterActuatorState(L, targetVal, dt)
    if isfield(L, 'MaxCv') && L.MaxCv > 0 && targetVal > 1.0
        target = max(0.0, min(1.0, targetVal / L.MaxCv));
    else
        target = max(0.0, min(1.0, targetVal));
    end

    if isfield(L, 'Tau') && L.Tau > dt
        alpha = 1.0 - exp(-dt / L.Tau);
        cur = 0.0;
        if isfield(L, 'State'), cur = L.State; end
        new_st = cur + alpha * (target - cur);
        if abs(new_st - target) < 1e-4, new_st = target; end
        L.State = new_st;
    else
        L.State = target;
    end
end

%% Helper: Outflow Limiter
function mdot = applyFlowLimiter(mdot, Links, LinkMap, PortMap, Nodes, dt, isLiquidLine)
    N_L = numel(Links);
    N_N = numel(Nodes);

    % Separate demand for standard nodes, ullage ports, and liquid ports
    demand_node = zeros(N_N, 1);
    demand_ull  = zeros(N_N, 1);
    demand_liq  = zeros(N_N, 1);

    for j = 1:N_L
        md = mdot(j);
        if md > 0
            u = LinkMap(j, 1);
            u_p = PortMap(j, 1);
            if u_p == 1, demand_ull(u) = demand_ull(u) + md;
            elseif u_p == 2, demand_liq(u) = demand_liq(u) + md;
            else, demand_node(u) = demand_node(u) + md;
            end
        elseif md < 0
            d = LinkMap(j, 2);
            d_p = PortMap(j, 2);
            if d_p == 1, demand_ull(d) = demand_ull(d) + abs(md);
            elseif d_p == 2, demand_liq(d) = demand_liq(d) + abs(md);
            else, demand_node(d) = demand_node(d) + abs(md);
            end
        end
    end

    % Compute scale factors
    scale_node = ones(N_N, 1);
    scale_ull  = ones(N_N, 1);
    scale_liq  = ones(N_N, 1);

    for i = 1:N_N
        if isfield(Nodes(i), 'Fixed') && Nodes(i).Fixed, continue; end
        if nargin >= 7 && isLiquidLine(i), continue; end
        if strcmpi(Nodes(i).Type, 'twozonetank')
            % Ullage
            avail_u = 0.5 * Nodes(i).Ullage.m / max(dt, 1e-4);
            if demand_ull(i) > avail_u && demand_ull(i) > 0
                scale_ull(i) = avail_u / demand_ull(i);
            end
            % Liquid
            avail_l = 0.5 * Nodes(i).Liquid.m / max(dt, 1e-4);
            if demand_liq(i) > avail_l && demand_liq(i) > 0
                scale_liq(i) = avail_l / demand_liq(i);
            end
        else
            avail_m = 0.5 * Nodes(i).m / max(dt, 1e-4);
            if demand_node(i) > avail_m && demand_node(i) > 0
                scale_node(i) = avail_m / demand_node(i);
            end
        end
    end

    % Apply scale factor to links
    for j = 1:N_L
        md = mdot(j);
        if md > 0
            u = LinkMap(j, 1);
            u_p = PortMap(j, 1);
            if u_p == 1, s = scale_ull(u);
            elseif u_p == 2, s = scale_liq(u);
            else, s = scale_node(u);
            end
            mdot(j) = md * s;
        elseif md < 0
            d = LinkMap(j, 2);
            d_p = PortMap(j, 2);
            if d_p == 1, s = scale_ull(d);
            elseif d_p == 2, s = scale_liq(d);
            else, s = scale_node(d);
            end
            mdot(j) = md * s;
        end
    end
end

%% Helper: Accumulate Port Fluxes for TwoZoneTanks
function [dm_in_ull, dm_out_ull, dE_in_ull, dE_out_ull, ...
          dm_in_liq, dm_out_liq, dE_in_liq, dE_out_liq] = accumulateTwoZonePortFluxes(...
          LinkMap, PortMap, mdot_pos, mdot_neg, E_pos, E_neg, N_N)

    dm_in_ull  = zeros(N_N, 1);
    dm_out_ull = zeros(N_N, 1);
    dE_in_ull  = zeros(N_N, 1);
    dE_out_ull = zeros(N_N, 1);

    dm_in_liq  = zeros(N_N, 1);
    dm_out_liq = zeros(N_N, 1);
    dE_in_liq  = zeros(N_N, 1);
    dE_out_liq = zeros(N_N, 1);

    N_L = size(LinkMap, 1);
    for j = 1:N_L
        u = LinkMap(j, 1);
        d = LinkMap(j, 2);
        u_p = PortMap(j, 1);
        d_p = PortMap(j, 2);

        % Outflow from Upstream (forward flow leaves Up)
        if mdot_pos(j) > 0 || E_pos(j) > 0
            if u_p == 1
                dm_out_ull(u) = dm_out_ull(u) + mdot_pos(j);
                dE_out_ull(u) = dE_out_ull(u) + E_pos(j);
            elseif u_p == 2
                dm_out_liq(u) = dm_out_liq(u) + mdot_pos(j);
                dE_out_liq(u) = dE_out_liq(u) + E_pos(j);
            end
        end

        % Inflow into Downstream (forward flow enters Down)
        if mdot_pos(j) > 0 || E_pos(j) > 0
            if d_p == 1
                dm_in_ull(d) = dm_in_ull(d) + mdot_pos(j);
                dE_in_ull(d) = dE_in_ull(d) + E_pos(j);
            elseif d_p == 2
                dm_in_liq(d) = dm_in_liq(d) + mdot_pos(j);
                dE_in_liq(d) = dE_in_liq(d) + E_pos(j);
            end
        end

        % Outflow from Downstream (reverse flow leaves Down)
        if mdot_neg(j) > 0 || E_neg(j) > 0
            if d_p == 1
                dm_out_ull(d) = dm_out_ull(d) + mdot_neg(j);
                dE_out_ull(d) = dE_out_ull(d) + E_neg(j);
            elseif d_p == 2
                dm_out_liq(d) = dm_out_liq(d) + mdot_neg(j);
                dE_out_liq(d) = dE_out_liq(d) + E_neg(j);
            end
        end

        % Inflow into Upstream (reverse flow enters Up)
        if mdot_neg(j) > 0 || E_neg(j) > 0
            if u_p == 1
                dm_in_ull(u) = dm_in_ull(u) + mdot_neg(j);
                dE_in_ull(u) = dE_in_ull(u) + E_neg(j);
            elseif u_p == 2
                dm_in_liq(u) = dm_in_liq(u) + mdot_neg(j);
                dE_in_liq(u) = dE_in_liq(u) + E_neg(j);
            end
        end
    end
end
