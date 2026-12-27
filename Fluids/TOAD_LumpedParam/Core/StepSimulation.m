function [State, FlowRates, System] = StepSimulation(State, dt, System, LinkStates)
% STEPSIMULATION Universal lumped-parameter fluid & thermal network solver.
%
% Core Physics & Numerics:
%   - Pre-flow coupled SPD graph-Laplacian Kirchhoff solver (Stand A Picard A\b)
%     for incompressible liquid line networks.
%   - Exact-EOS backward-Euler implicit pressure solver for compressible gas
%     and purging Line nodes (exact choked decoupling, regulator/relief slopes,
%     datum-independent implicit outflow enthalpy).
%   - Two-phase (U_liq, U_gas) energy conservation on Line nodes with a single
%     dimensionless liquid volume-fraction phase threshold.
%   - Hydrostatic head (rho*g*h) and physical gas unporting on TwoZoneTank
%     bottom (Liquid) ports.
%   - Unified StepThermalNetwork hookup (COPV 3-layer wall + tank wall/interface HT).
%
% Pablo Plata

    if nargin < 4, LinkStates = []; end

    %% 1. Direct Canonical Topology Arrays
    Nodes          = State.NodeArray;
    Links          = System.LinkArray;
    LinkMap        = System.LinkMap;
    PortMap        = System.PortMap;
    NodeNames      = {Nodes.Name};
    LinkNames      = {Links.Name};
    ValidNodeNames = System.ValidNodeNames;
    ValidLinkNames = System.ValidLinkNames;
    N_N            = numel(Nodes);
    N_L            = numel(Links);

    %% 2. Actuator Dynamics & Active Cv
    if ~isempty(LinkStates)
        Links = applyActuatorCommands(Links, LinkNames, LinkStates, dt);
    end
    for j = 1:N_L
        if Links(j).MaxCv > 0.0
            Links(j).Cv = Links(j).MaxCv * Links(j).State;
        end
    end

    %% 3. Pre-Solve 1: Coupled SPD Kirchhoff for Incompressible Liquid Line Nodes
    [Nodes, isLiquidLine, isPurgingLine] = solveLiquidLinePressures(Nodes, Links, LinkMap, PortMap);

    %% 4. Extract Start-of-Step Port States for All Links
    UpProps   = repmat(struct('P', 0, 'T', 293.15, 'rho', 1.18, 'gamma', 1.4, 'h', 0, 'u', 0, 'm', 0), N_L, 1);
    DownProps = UpProps;
    P_up      = zeros(N_L, 1);
    P_down    = zeros(N_L, 1);

    for j = 1:N_L
        [P_up(j), UpProps(j)]     = extractPortState(Nodes(LinkMap(j, 1)), PortMap(j, 1));
        [P_down(j), DownProps(j)] = extractPortState(Nodes(LinkMap(j, 2)), PortMap(j, 2));
    end

    %% 5. Pre-Solve 2: Exact-EOS Backward-Euler Pressure Solve (Gas & Purging Nodes)
    [P_up_eff, P_down_eff, P_star_nodes] = solveImplicitGasPressures( ...
        Nodes, Links, LinkMap, PortMap, P_up, P_down, UpProps, DownProps, dt, isLiquidLine, isPurgingLine);

    %% 6. Link Flow & Heat Transfer Evaluation at Converged P*
    [mdot_links, isChoked_links, flowDir_links, Qdot_links] = CalculateLinkFlow( ...
        Links, P_up_eff, P_down_eff, UpProps, DownProps, dt);

    %% 7. Flux Accumulation over Unified LinkMap
    mdot_pos = max(mdot_links, 0.0);
    mdot_neg = max(-mdot_links, 0.0);

    h_up_vec   = [UpProps.h]';
    h_down_vec = [DownProps.h]';

    Q_pos = max(Qdot_links, 0.0);
    Q_neg = max(-Qdot_links, 0.0);

    E_pos = mdot_pos .* h_up_vec   + Q_pos;
    E_neg = mdot_neg .* h_down_vec + Q_neg;

    u_nodes = LinkMap(:, 1);
    d_nodes = LinkMap(:, 2);

    dm_in_node  = accumarray(d_nodes, mdot_pos, [N_N, 1]) + accumarray(u_nodes, mdot_neg, [N_N, 1]);
    dm_out_node = accumarray(u_nodes, mdot_pos, [N_N, 1]) + accumarray(d_nodes, mdot_neg, [N_N, 1]);
    dE_in_node  = accumarray(d_nodes, E_pos,    [N_N, 1]) + accumarray(u_nodes, E_neg,    [N_N, 1]);

    [dm_in_ull, dm_out_ull, dE_in_ull, dE_out_ull, ...
     dm_in_liq, dm_out_liq, dE_in_liq, dE_out_liq] = accumulateTwoZonePortFluxes( ...
        Nodes, LinkMap, PortMap, mdot_pos, mdot_neg, E_pos, E_neg, N_N);

    %% 8. Unified Thermal Network Hookup (COPV 3-Layer Wall + Tank Wall/Interface HT)
    if isfield(State, 'Thermal')
        copvIdx = find(strcmp(NodeNames, 'TK_N2'), 1);
        if ~isempty(copvIdx)
            State.COPV_Flowing = (dm_in_node(copvIdx) + dm_out_node(copvIdx)) > 1e-4;
        end
        oxPrIdx = find(strcmp(LinkNames, 'Press_OX'), 1);
        fuPrIdx = find(strcmp(LinkNames, 'Press_FU'), 1);
        if ~isempty(oxPrIdx), State.mdot_pr_ox = max(0.0, mdot_links(oxPrIdx)); end
        if ~isempty(fuPrIdx), State.mdot_pr_fu = max(0.0, mdot_links(fuPrIdx)); end

        env = struct('T_amb', 293.15, 'WindVel', 1.5, 'P_atm', 101325.0);
        if isfield(System, 'Env') && isstruct(System.Env)
            env = System.Env;
        end
        [~, State] = StepThermalNetwork(State, dt, env);
    end

    %% 9. Discrete (m, U) Conservation Stepping for All Nodes
    for i = 1:N_N
        if Nodes(i).Fixed
            continue;
        end

        switch lower(Nodes(i).Type)
            case {'gas', 'controlvolume'}
                % Datum-independent implicit outflow enthalpy: h^{n+1} = u^{n+1} + P/rho
                dm_in   = dm_in_node(i) * dt;
                dm_out  = dm_out_node(i) * dt;
                m_new   = max(1e-5, Nodes(i).m + dm_in - dm_out);
                dm_eff  = Nodes(i).m + dm_in - m_new;
                rho_new = m_new / Nodes(i).V;

                q_node = 0.0;
                if isfield(State, 'Q_nodes') && isfield(State.Q_nodes, ValidNodeNames{i})
                    q_node = State.Q_nodes.(ValidNodeNames{i});
                end
                zrt_out = Nodes(i).P / max(Nodes(i).rho, 1e-4);
                U_new   = (Nodes(i).U + dE_in_node(i) * dt + q_node - dm_eff * zrt_out) / (1.0 + dm_eff / m_new);
                u_new   = U_new / m_new;

                props = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_new, rho_new);
                Nodes(i).m     = m_new;
                Nodes(i).U     = U_new;
                Nodes(i).u     = u_new;
                Nodes(i).rho   = rho_new;
                Nodes(i).P     = props.P;
                Nodes(i).T     = props.T;
                Nodes(i).h     = props.h;
                Nodes(i).gamma = props.gamma;

            case 'twozonetank'
                % Stratified tank with Ullage gas and Liquid zones
                dm_u = (dm_in_ull(i) - dm_out_ull(i)) * dt;
                dE_u = (dE_in_ull(i) - dE_out_ull(i)) * dt;
                m_ull_new = max(1e-4, Nodes(i).Ullage.m + dm_u);
                U_ull_new = Nodes(i).Ullage.U + dE_u;

                dm_l = (dm_in_liq(i) - dm_out_liq(i)) * dt;
                dE_l = (dE_in_liq(i) - dE_out_liq(i)) * dt;
                m_liq_new = max(0.0, Nodes(i).Liquid.m + dm_l);
                U_liq_new = Nodes(i).Liquid.U + dE_l;

                ref_rho = Nodes(i).Liquid.rho;
                if ref_rho <= 100.0
                    ref_rho = getLineLiquidRefRho(Nodes(i).Fluid);
                end
                V_liq_new = min(Nodes(i).V - 1e-5, m_liq_new / ref_rho);
                V_ull_new = max(Nodes(i).V - V_liq_new, 1e-5);

                % Boundary PdV work between moving ullage/liquid interface
                dV_ull = V_ull_new - Nodes(i).Ullage.V;
                dV_liq = V_liq_new - Nodes(i).Liquid.V;
                U_ull_new = U_ull_new - Nodes(i).P * dV_ull;
                U_liq_new = U_liq_new - Nodes(i).P * dV_liq;

                if isfield(State, 'Q_nodes')
                    fn_u = [ValidNodeNames{i}, '_ull'];
                    fn_l = [ValidNodeNames{i}, '_liq'];
                    if isfield(State.Q_nodes, fn_u), U_ull_new = U_ull_new + State.Q_nodes.(fn_u); end
                    if isfield(State.Q_nodes, fn_l), U_liq_new = U_liq_new + State.Q_nodes.(fn_l); end
                end

                if m_liq_new > 1e-4
                    u_liq_new = U_liq_new / m_liq_new;
                    props_liq = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_liq_new, ref_rho);
                else
                    m_liq_new = 0.0;
                    U_liq_new = 0.0;
                    u_liq_new = Nodes(i).Liquid.u;
                    props_liq = struct('T', Nodes(i).Liquid.T, 'rho', ref_rho);
                end

                rho_ull_new = m_ull_new / V_ull_new;
                u_ull_new   = U_ull_new / m_ull_new;
                props_ull   = FluidProperties(Nodes(i).Ullage.Fluid, 'From_u_rho', u_ull_new, rho_ull_new);

                P_tank = props_ull.P;
                Nodes(i).P = P_tank;

                Nodes(i).Ullage.m   = m_ull_new;
                Nodes(i).Ullage.U   = U_ull_new;
                Nodes(i).Ullage.V   = V_ull_new;
                Nodes(i).Ullage.P   = P_tank;
                Nodes(i).Ullage.T   = props_ull.T;
                Nodes(i).Ullage.rho = rho_ull_new;
                Nodes(i).Ullage.u   = u_ull_new;
                Nodes(i).Ullage.h   = props_ull.h;

                Nodes(i).Liquid.m   = m_liq_new;
                Nodes(i).Liquid.U   = U_liq_new;
                Nodes(i).Liquid.V   = V_liq_new;
                Nodes(i).Liquid.P   = P_tank;
                Nodes(i).Liquid.T   = props_liq.T;
                Nodes(i).Liquid.rho = props_liq.rho;
                Nodes(i).Liquid.u   = u_liq_new;
                Nodes(i).Liquid.h   = u_liq_new + P_tank / props_liq.rho;

            case {'line', 'liquidline'}
                % Two-phase separate-(U_liq, U_gas) control volume line
                rho_l_ref = getLineLiquidRefRho(Nodes(i).Fluid);
                m_liq_min = 1e-3 * rho_l_ref * Nodes(i).V; % Dimensionless 0.1% liquid volume fraction

                inLinks  = find(LinkMap(:, 2) == i);
                outLinks = find(LinkMap(:, 1) == i);
                dm_gas_in = 0.0; dE_gas_in = 0.0;
                dm_liq_in = 0.0; dE_liq_in = 0.0;
                Q_net     = 0.0;

                for k = 1:numel(inLinks)
                    l_idx = inLinks(k);
                    Q_net = Q_net + (Q_pos(l_idx) - Q_neg(l_idx)) * dt;
                    md = mdot_pos(l_idx);
                    if md > 0.0
                        if UpProps(l_idx).rho < 600.0
                            dm_gas_in = dm_gas_in + md * dt;
                            dE_gas_in = dE_gas_in + md * UpProps(l_idx).h * dt;
                        else
                            dm_liq_in = dm_liq_in + md * dt;
                            dE_liq_in = dE_liq_in + md * UpProps(l_idx).h * dt;
                        end
                    end
                end
                for k = 1:numel(outLinks)
                    l_idx = outLinks(k);
                    Q_net = Q_net + (Q_neg(l_idx) - Q_pos(l_idx)) * dt;
                    md = mdot_neg(l_idx);
                    if md > 0.0
                        if DownProps(l_idx).rho < 600.0
                            dm_gas_in = dm_gas_in + md * dt;
                            dE_gas_in = dE_gas_in + md * DownProps(l_idx).h * dt;
                        else
                            dm_liq_in = dm_liq_in + md * dt;
                            dE_liq_in = dE_liq_in + md * DownProps(l_idx).h * dt;
                        end
                    end
                end

                % Outgoing mass: liquid leaves first; any mid-step excess volume leaves at gas density
                V_liq_old   = min(Nodes(i).V, Nodes(i).m_liq / rho_l_ref);
                V_gas_old   = max(0.0, Nodes(i).V - V_liq_old);
                P_work      = P_star_nodes(i);
                rho_gas_old = max(Nodes(i).m_gas / max(V_gas_old, 0.02 * Nodes(i).V), 0.1);

                dm_tot_out = dm_out_node(i) * dt;
                if Nodes(i).m_liq >= m_liq_min
                    dm_liq_out = min(Nodes(i).m_liq, dm_tot_out);
                    dm_gas_out = (dm_tot_out - dm_liq_out) * (rho_gas_old / rho_l_ref);
                else
                    dm_liq_out = 0.0;
                    dm_gas_out = dm_tot_out;
                end

                m_liq_new  = max(0.0, Nodes(i).m_liq + dm_liq_in - dm_liq_out);
                m_gas_new  = max(1e-5, Nodes(i).m_gas + dm_gas_in - dm_gas_out);
                dm_gas_eff = Nodes(i).m_gas + dm_gas_in - m_gas_new;

                V_liq_new = min(Nodes(i).V, m_liq_new / rho_l_ref);
                V_gas_new = max(0.0, Nodes(i).V - V_liq_new);
                dV_gas    = V_gas_new - V_gas_old;
                dV_liq    = V_liq_new - V_liq_old;

                % True phase-specific outflow enthalpies (datum-independent)
                if Nodes(i).m_liq > 1e-6
                    u_liq_old = Nodes(i).U_liq / Nodes(i).m_liq;
                else
                    u_liq_old = Nodes(i).u;
                end
                h_liq_out = u_liq_old + P_work / rho_l_ref;
                zrt_gas   = P_work / rho_gas_old;

                U_liq_new = Nodes(i).U_liq + dE_liq_in - dm_liq_out * h_liq_out - P_work * dV_liq;
                Q_gas_in  = 0.0;
                if m_liq_new >= m_liq_min
                    U_liq_new = U_liq_new + Q_net;
                else
                    Q_gas_in = Q_net;
                end
                U_gas_rhs = Nodes(i).U_gas + dE_gas_in + Q_gas_in - P_work * dV_gas - dm_gas_eff * zrt_gas;
                U_gas_new = U_gas_rhs / (1.0 + dm_gas_eff / m_gas_new);

                % Phase state evaluation using dimensionless volume fraction
                if m_liq_new < m_liq_min
                    m_liq_new = 0.0;
                    U_liq_new = 0.0;
                    rho_gas   = m_gas_new / Nodes(i).V;
                    u_gas_new = U_gas_new / m_gas_new;
                    props     = FluidProperties('Nitrogen', 'From_u_rho', u_gas_new, rho_gas);

                    P_line     = props.P;
                    T_line     = props.T;
                    rho_bulk   = rho_gas;
                    u_bulk     = u_gas_new;
                    h_bulk     = props.h;
                    gamma_line = props.gamma;

                elseif isPurgingLine(i) || dm_gas_in > 0.0
                    u_liq_new = U_liq_new / m_liq_new;
                    props_l   = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_liq_new, rho_l_ref);
                    u_gas_new = U_gas_new / m_gas_new;
                    if V_gas_new > 1e-9
                        props_g = FluidProperties('Nitrogen', 'From_u_rho', u_gas_new, m_gas_new / V_gas_new);
                        P_line  = props_g.P;
                    else
                        P_line  = P_star_nodes(i);
                    end

                    T_line     = props_l.T;
                    rho_bulk   = rho_l_ref;
                    u_bulk     = u_liq_new;
                    h_bulk     = u_liq_new + P_line / rho_l_ref;
                    gamma_line = 1.15;

                else
                    % Pure incompressible liquid line (pressure converged by pre-flow SPD Kirchhoff)
                    P_line     = Nodes(i).P;
                    u_liq_new  = U_liq_new / m_liq_new;
                    m_liq_new  = rho_l_ref * Nodes(i).V;
                    U_liq_new  = u_liq_new * m_liq_new;
                    props_l    = FluidProperties(Nodes(i).Fluid, 'From_u_rho', u_liq_new, rho_l_ref);

                    T_line     = props_l.T;
                    rho_bulk   = rho_l_ref;
                    u_bulk     = u_liq_new;
                    h_bulk     = u_liq_new + P_line / rho_l_ref;
                    gamma_line = 1.15;
                end

                Nodes(i).m_liq = m_liq_new;
                Nodes(i).U_liq = U_liq_new;
                Nodes(i).m_gas = m_gas_new;
                Nodes(i).U_gas = U_gas_new;
                Nodes(i).m     = m_liq_new + m_gas_new;
                Nodes(i).U     = U_liq_new + U_gas_new;
                Nodes(i).u     = u_bulk;
                Nodes(i).rho   = rho_bulk;
                Nodes(i).P     = P_line;
                Nodes(i).T     = T_line;
                Nodes(i).h     = h_bulk;
                Nodes(i).gamma = gamma_line;

            case 'combustor'
                % Pluggable combustion chamber node
                inLinks = find(LinkMap(:, 2) == i);
                Inflow = struct('mdot_ox', 0.0, 'mdot_fu', 0.0, 'mdot_n2', 0.0, ...
                                'h_ox', 0.0, 'h_fu', 0.0, 'h_n2', 0.0);

                for k = 1:numel(inLinks)
                    l_idx = inLinks(k);
                    md = mdot_links(l_idx);
                    if md > 1e-6
                        src_node  = Nodes(LinkMap(l_idx, 1));
                        src_fluid = lower(src_node.Fluid);
                        isGasSrc  = (UpProps(l_idx).rho < 600.0);
                        if isGasSrc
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

                outLinks = find(LinkMap(:, 1) == i);
                Nozzle = struct('A_throat', 1.2810e-3, 'Cd', 1.0, 'P_back', 101325.0);
                nozzle_link_idx = 0;
                for k = 1:numel(outLinks)
                    l_idx = outLinks(k);
                    if Links(l_idx).A > 0.0
                        Nozzle.A_throat = Links(l_idx).A;
                        Nozzle.Cd       = Links(l_idx).Cd;
                        Nozzle.P_back   = P_down(l_idx);
                        nozzle_link_idx = l_idx;
                        break;
                    end
                end

                % Ignition command: explicit LinkStates.IGN when provided, else dual-prop auto-ignition
                if isstruct(LinkStates) && isfield(LinkStates, 'IGN') && ...
                   ~isempty(LinkStates.IGN) && ~isnan(double(LinkStates.IGN))
                    IGN = (double(LinkStates.IGN) > 0.5);
                else
                    IGN = (Inflow.mdot_ox > 0.01) && (Inflow.mdot_fu > 0.01);
                end

                [Nodes(i), mdot_nozzle, ~] = SKIPPER_Model(Nodes(i), Inflow, Nozzle, dt, IGN);

                if nozzle_link_idx > 0
                    mdot_links(nozzle_link_idx) = mdot_nozzle;
                end
        end
    end

    %% 10. Pack Synchronized Output Structs
    FlowRates = struct();
    for j = 1:N_L
        fn = ValidLinkNames{j};
        if strcmpi(Links(j).Type, 'thermal')
            FlowRates.(fn) = Qdot_links(j);
        else
            FlowRates.(fn) = mdot_links(j);
        end
        Links(j).Flow     = mdot_links(j);
        Links(j).Q        = Qdot_links(j);
        Links(j).IsChoked = isChoked_links(j);
        Links(j).FlowDir  = flowDir_links(j);
        System.Links.(fn) = Links(j);
        System.Link.State.(fn) = Links(j).State;
    end

    for i = 1:N_N
        State.Nodes.(ValidNodeNames{i}) = Nodes(i);
    end
    State.NodeArray  = Nodes;
    System.NodeArray = Nodes;
    System.LinkArray = Links;
    State.LinkStates = System.Link.State;
    State.Time       = State.Time + dt;
end

%% =========================================================================
%% Helper 1: Pre-Flow Coupled SPD Kirchhoff Solve for Liquid Line Networks
%% =========================================================================
function [Nodes, isLiquidLine, isPurgingLine] = solveLiquidLinePressures(Nodes, Links, LinkMap, PortMap)
    N_N = numel(Nodes);
    N_L = numel(Links);
    isLiquidLine  = false(N_N, 1);
    isPurgingLine = false(N_N, 1);
    rho_ref_vec   = zeros(N_N, 1);

    for i = 1:N_N
        if Nodes(i).Fixed, continue; end
        nt = lower(Nodes(i).Type);
        if ~(strcmp(nt, 'line') || strcmp(nt, 'liquidline')), continue; end

        rho_l = getLineLiquidRefRho(Nodes(i).Fluid);
        V_liq_frac = Nodes(i).m_liq / (rho_l * Nodes(i).V);
        if V_liq_frac < 1e-3
            continue; % Pure gas line -> implicit gas solver
        end

        % Check if an open pressurized gas link feeds node i
        inLinks = find(LinkMap(:, 2) == i);
        hasGasSupply = false;
        for k = 1:numel(inLinks)
            l_idx = inLinks(k);
            L = Links(l_idx);
            if strcmpi(L.Type, 'thermal'), continue; end
            if ~(L.Cv > 1e-6 || L.A > 0.0), continue; end
            [P_u, rho_u] = getPortPRho(Nodes(LinkMap(l_idx, 1)), PortMap(l_idx, 1));
            if rho_u < 600.0 && P_u > 101325.0 + 500.0
                hasGasSupply = true;
                break;
            end
        end

        if hasGasSupply || (1.0 - V_liq_frac) > 1e-3
            isPurgingLine(i) = true;
        else
            isLiquidLine(i) = true;
            rho_ref_vec(i)  = rho_l;
        end
    end

    liqIdx = find(isLiquidLine);
    M = numel(liqIdx);
    if M == 0
        return;
    end

    nodeToRow = zeros(N_N, 1);
    nodeToRow(liqIdx) = 1:M;

    act_u   = zeros(N_L, 1);
    act_d   = zeros(N_L, 1);
    act_up  = zeros(N_L, 1);
    act_dp  = zeros(N_L, 1);
    act_K   = zeros(N_L, 1);
    act_one = false(N_L, 1);
    nAct = 0;

    for j = 1:N_L
        u = LinkMap(j, 1);
        d = LinkMap(j, 2);
        if ~isLiquidLine(u) && ~isLiquidLine(d), continue; end

        L = Links(j);
        if strcmpi(L.Type, 'thermal'), continue; end

        if ~isLiquidLine(u)
            [~, rho_u] = getPortPRho(Nodes(u), PortMap(j, 1));
            if rho_u < 600.0, continue; end
        end

        if isLiquidLine(u)
            rho_eff = rho_ref_vec(u);
        else
            [~, rho_eff] = getPortPRho(Nodes(u), PortMap(j, 1));
        end

        K_lnk = computeLiquidLinkK(L, rho_eff);
        if K_lnk > 0.0
            nAct = nAct + 1;
            act_u(nAct)   = u;
            act_d(nAct)   = d;
            act_up(nAct)  = PortMap(j, 1);
            act_dp(nAct)  = PortMap(j, 2);
            act_K(nAct)   = K_lnk;
            act_one(nAct) = isLinkOneWay(L);
        end
    end

    if nAct == 0
        return;
    end

    P_liq = zeros(M, 1);
    for idx = 1:M
        P_liq(idx) = Nodes(liqIdx(idx)).P;
    end
    P_prev_liq = P_liq;

    reg_eps = 1e-12;
    for iter = 1:8
        A = eye(M) * reg_eps;
        b = P_prev_liq * reg_eps;

        for k = 1:nAct
            u = act_u(k);
            d = act_d(k);
            ru = nodeToRow(u);
            rd = nodeToRow(d);

            if ru > 0, Pu = P_liq(ru); else, [Pu, ~] = getPortPRho(Nodes(u), act_up(k)); end
            if rd > 0, Pd = P_liq(rd); else, [Pd, ~] = getPortPRho(Nodes(d), act_dp(k)); end

            if act_one(k) && (Pu <= Pd), continue; end

            C = act_K(k) / sqrt(max(abs(Pu - Pd), 500.0));
            if ru > 0 && rd > 0
                A(ru, ru) = A(ru, ru) + C;
                A(rd, rd) = A(rd, rd) + C;
                A(ru, rd) = A(ru, rd) - C;
                A(rd, ru) = A(rd, ru) - C;
            elseif ru > 0
                A(ru, ru) = A(ru, ru) + C;
                b(ru)     = b(ru)     + C * Pd;
            else
                A(rd, rd) = A(rd, rd) + C;
                b(rd)     = b(rd)     + C * Pu;
            end
        end

        P_sol = max(1000.0, min(6e7, A \ b));
        maxDelta = max(abs(P_sol - P_liq));
        P_liq = P_sol;
        if maxDelta < 10.0
            break;
        end
    end

    for idx = 1:M
        Nodes(liqIdx(idx)).P = P_liq(idx);
    end
end

%% =========================================================================
%% Helper 2: Exact-EOS Backward-Euler Solver for Gas & Purging Nodes
%% =========================================================================
function [P_up_eff, P_down_eff, P_star_nodes] = solveImplicitGasPressures( ...
        Nodes, Links, LinkMap, PortMap, P_up, P_down, UpProps, DownProps, dt, isLiquidLine, isPurgingLine)

    N_N = numel(Nodes);
    N_L = numel(Links);

    P_up_eff     = P_up;
    P_down_eff   = P_down;
    P_star_nodes = [Nodes.P]';

    isImplicitNode = false(N_N, 1);
    for i = 1:N_N
        if Nodes(i).Fixed, continue; end
        nt = lower(Nodes(i).Type);
        if strcmp(nt, 'gas') || strcmp(nt, 'controlvolume')
            isImplicitNode(i) = true;
        elseif (strcmp(nt, 'line') || strcmp(nt, 'liquidline')) && ~isLiquidLine(i)
            isImplicitNode(i) = true;
        end
    end

    impIdx = find(isImplicitNode);
    M = numel(impIdx);
    if M == 0
        return;
    end

    nodeToRow = zeros(N_N, 1);
    nodeToRow(impIdx) = 1:M;

    impV       = zeros(M, 1);
    impM_gas0  = zeros(M, 1);
    impU_gas0  = zeros(M, 1);
    impM_liq0  = zeros(M, 1);
    impRhoL    = zeros(M, 1);
    impZrt0    = zeros(M, 1);
    impGamma   = 1.4 * ones(M, 1);
    impIsPurge = false(M, 1);
    impIsLine  = false(M, 1);
    impIsO2    = false(M, 1);

    for r = 1:M
        i  = impIdx(r);
        nt = lower(Nodes(i).Type);
        impV(r)       = Nodes(i).V;
        impIsPurge(r) = isPurgingLine(i);
        impIsLine(r)  = strcmp(nt, 'line') || strcmp(nt, 'liquidline');
        if impIsLine(r)
            impM_gas0(r) = max(1e-5, Nodes(i).m_gas);
            impU_gas0(r) = Nodes(i).U_gas;
            impM_liq0(r) = max(0.0, Nodes(i).m_liq);
            impRhoL(r)   = getLineLiquidRefRho(Nodes(i).Fluid);
            V_g0         = max(0.02 * impV(r), impV(r) - min(impV(r), impM_liq0(r) / impRhoL(r)));
            impZrt0(r)   = Nodes(i).P / max(impM_gas0(r) / V_g0, 0.1);
            impGamma(r)  = 1.4;
        else
            impM_gas0(r) = max(1e-5, Nodes(i).m);
            impU_gas0(r) = Nodes(i).U;
            impIsO2(r)   = contains(lower(Nodes(i).Fluid), 'ox');
            impZrt0(r)   = Nodes(i).P / max(Nodes(i).rho, 1e-4);
            impGamma(r)  = max(1.05, Nodes(i).gamma);
        end
    end

    touchMask = false(N_L, 1);
    for j = 1:N_L
        if isImplicitNode(LinkMap(j, 1)) || isImplicitNode(LinkMap(j, 2))
            if strcmpi(Links(j).Type, 'thermal') || Links(j).Cv > 1e-9 || Links(j).A > 0.0
                touchMask(j) = true;
            end
        end
    end

    tLinks = find(touchMask);
    if isempty(tLinks)
        return;
    end

    subLinks   = Links(tLinks);
    subUpProps = UpProps(tLinks);
    subDnProps = DownProps(tLinks);
    subU       = LinkMap(tLinks, 1);
    subD       = LinkMap(tLinks, 2);
    subUpPort  = PortMap(tLinks, 1);
    subDnPort  = PortMap(tLinks, 2);
    subPu      = P_up(tLinks);
    subPd      = P_down(tLinks);
    N_sub      = numel(tLinks);

    subTypes    = lower({subLinks.Type});
    subIsReg    = strcmp(subTypes, 'regulator');
    subIsRel    = strcmp(subTypes, 'relief');
    subIsThm    = strcmp(subTypes, 'thermal');
    subIsOneWay = false(N_sub, 1);
    subPset     = [subLinks.P_set]';
    subSPE      = [subLinks.SPE]';
    subDroop    = [subLinks.Droop]';
    subPcrack   = [subLinks.P_crack]';
    subCdA      = zeros(N_sub, 1);
    for k = 1:N_sub
        L = subLinks(k);
        subIsOneWay(k) = isLinkOneWay(L);
        if L.Cv > 0.0
            subCdA(k) = L.Cv * 2.402e-5 * 0.7071067811865475;
        elseif L.A > 0.0
            subCdA(k) = L.A * L.Cd;
        end
    end

    P_cur = P_star_nodes(impIdx);
    for iter = 1:12
        [R_pv, R_hat, md_sub, chk_sub, subPu, subPd, ZRT_eos, V_gas_tr] = evalExactEOSResidual( ...
            P_cur, subLinks, subUpProps, subDnProps, subU, subD, subUpPort, subDnPort, subPu, subPd, ...
            nodeToRow, impV, impM_gas0, impU_gas0, impM_liq0, impRhoL, impZrt0, impIsPurge, impIsLine, impIsO2, dt);

        if max(abs(R_hat)) < 2e-4
            break;
        end

        J = diag(max(V_gas_tr, 1e-12));

        for k = 1:N_sub
            if subIsThm(k), continue; end
            u  = subU(k);
            d  = subD(k);
            ru = nodeToRow(u);
            rd = nodeToRow(d);
            md = md_sub(k);
            Pu = subPu(k);
            Pd = subPd(k);
            dP = Pu - Pd;

            rho_flow = subUpProps(k).rho;
            if md < 0.0, rho_flow = subDnProps(k).rho; end
            isLiqFlow = (rho_flow >= 600.0);

            g_u = 0.0;
            g_d = 0.0;
            if chk_sub(k)
                if md >= 0.0
                    g_u = md / max(Pu, 1000.0);
                else
                    g_d = abs(md) / max(Pd, 1000.0);
                end
            else
                if abs(md) > 1e-12
                    g_sub = abs(md) / (2.0 * max(abs(dP), 1.0));
                elseif ~subIsReg(k) && ~subIsRel(k) && (~subIsOneWay(k) || dP >= 0.0) && subCdA(k) > 0.0
                    rho_avg = 0.5 * (subUpProps(k).rho + subDnProps(k).rho);
                    g_sub   = subCdA(k) * sqrt(2.0 * max(rho_avg, 0.1)) / (2.0 * sqrt(10.0));
                else
                    g_sub = 0.0;
                end
                g_u = g_sub;
                g_d = g_sub;
            end

            if subIsReg(k)
                P_tgt = subPset(k) - subSPE(k) * Pu;
                if Pd < P_tgt && md > 1e-12 && (P_tgt - Pd) < subDroop(k)
                    g_d = g_d + md / max(P_tgt - Pd, 100.0);
                end
            end
            if subIsRel(k)
                if Pu > subPcrack(k) && md > 1e-12 && (Pu - subPcrack(k)) < subDroop(k)
                    g_u = g_u + md / max(Pu - subPcrack(k), 100.0);
                end
            end

            if ru > 0
                if impIsPurge(ru) && isLiqFlow
                    sc_u = dt * (Pu / impRhoL(ru));
                else
                    sc_u = dt * impGamma(ru) * ZRT_eos(ru);
                end
                J(ru, ru) = J(ru, ru) + sc_u * g_u;
                if rd > 0, J(ru, rd) = J(ru, rd) - sc_u * g_d; end
            end
            if rd > 0
                if impIsPurge(rd) && isLiqFlow
                    sc_d = dt * (Pd / impRhoL(rd));
                else
                    sc_d = dt * impGamma(rd) * ZRT_eos(rd);
                end
                J(rd, rd) = J(rd, rd) + sc_d * g_d;
                if ru > 0, J(rd, ru) = J(rd, ru) - sc_d * g_u; end
            end
        end

        dP_step  = -(J \ R_pv);
        resNorm0 = norm(R_hat);
        alpha    = 1.0;
        P_best   = P_cur;
        for ls = 1:10
            P_try = max(max(1000.0, 0.25 * P_cur), min(min(6e7, 4.0 * P_cur), P_cur + alpha * dP_step));
            [~, R_hat_try] = evalExactEOSResidual( ...
                P_try, subLinks, subUpProps, subDnProps, subU, subD, subUpPort, subDnPort, subPu, subPd, ...
                nodeToRow, impV, impM_gas0, impU_gas0, impM_liq0, impRhoL, impZrt0, impIsPurge, impIsLine, impIsO2, dt);
            if norm(R_hat_try) < resNorm0
                P_best = P_try;
                break;
            end
            alpha = 0.5 * alpha;
        end

        maxRelStep = max(abs(P_best - P_cur) ./ max(P_cur, 1e4));
        P_cur = P_best;
        if maxRelStep < 1e-4
            break;
        end
    end

    P_star_nodes(impIdx) = P_cur;
    for j = 1:N_L
        u = LinkMap(j, 1);
        d = LinkMap(j, 2);
        if isImplicitNode(u) && PortMap(j, 1) == 0, P_up_eff(j)   = P_star_nodes(u); end
        if isImplicitNode(d) && PortMap(j, 2) == 0, P_down_eff(j) = P_star_nodes(d); end
    end
end

function [R_pv, R_hat, md_sub, chk_sub, subPu, subPd, ZRT_eos, V_gas_tr] = evalExactEOSResidual( ...
        P_cur, subLinks, subUpProps, subDnProps, subU, subD, subUpPort, subDnPort, subPu, subPd, ...
        nodeToRow, impV, impM_gas0, impU_gas0, impM_liq0, impRhoL, impZrt0, impIsPurge, impIsLine, impIsO2, dt)

    M = numel(P_cur);
    N_sub = numel(subLinks);
    for k = 1:N_sub
        ru = nodeToRow(subU(k));
        rd = nodeToRow(subD(k));
        if ru > 0 && subUpPort(k) == 0, subPu(k) = P_cur(ru); end
        if rd > 0 && subDnPort(k) == 0, subPd(k) = P_cur(rd); end
    end

    [md_sub, chk_sub, ~, q_sub] = CalculateLinkFlow(subLinks, subPu, subPd, subUpProps, subDnProps, dt);

    dm_gas_in  = zeros(M, 1); dE_gas_in = zeros(M, 1);
    dm_liq_in  = zeros(M, 1);
    dm_tot_out = zeros(M, 1);
    Q_in       = zeros(M, 1);

    for k = 1:N_sub
        ru = nodeToRow(subU(k));
        rd = nodeToRow(subD(k));
        q  = q_sub(k) * dt;
        if q ~= 0.0
            if rd > 0, Q_in(rd) = Q_in(rd) + q; end
            if ru > 0, Q_in(ru) = Q_in(ru) - q; end
        end

        md = md_sub(k);
        if md > 0.0
            dm = md * dt;
            if ru > 0, dm_tot_out(ru) = dm_tot_out(ru) + dm; end
            if rd > 0
                if impIsLine(rd) && subUpProps(k).rho >= 600.0
                    dm_liq_in(rd) = dm_liq_in(rd) + dm;
                else
                    dm_gas_in(rd) = dm_gas_in(rd) + dm;
                    dE_gas_in(rd) = dE_gas_in(rd) + dm * subUpProps(k).h;
                end
            end
        elseif md < 0.0
            dm = (-md) * dt;
            if rd > 0, dm_tot_out(rd) = dm_tot_out(rd) + dm; end
            if ru > 0
                if impIsLine(ru) && subDnProps(k).rho >= 600.0
                    dm_liq_in(ru) = dm_liq_in(ru) + dm;
                else
                    dm_gas_in(ru) = dm_gas_in(ru) + dm;
                    dE_gas_in(ru) = dE_gas_in(ru) + dm * subDnProps(k).h;
                end
            end
        end
    end

    u_tr     = zeros(M, 1);
    rho_eval = zeros(M, 1);
    V_gas_tr = zeros(M, 1);
    m_gas_tr = zeros(M, 1);

    for r = 1:M
        if impIsLine(r) && impIsPurge(r)
            V_liq_0 = min(impV(r), impM_liq0(r) / impRhoL(r));
            V_gas_0 = max(0.0, impV(r) - V_liq_0);
            rho_g0  = max(impM_gas0(r) / max(V_gas_0, 0.02 * impV(r)), 0.1);

            dm_liq_out = min(impM_liq0(r), dm_tot_out(r));
            dm_gas_out = (dm_tot_out(r) - dm_liq_out) * (rho_g0 / impRhoL(r));

            m_liq_1    = max(0.0, impM_liq0(r) + dm_liq_in(r) - dm_liq_out);
            V_gas_1    = max(0.0, impV(r) - min(impV(r), m_liq_1 / impRhoL(r)));
            m_gas_1    = max(1e-5, impM_gas0(r) + dm_gas_in(r) - dm_gas_out);
            dm_gas_eff = impM_gas0(r) + dm_gas_in(r) - m_gas_1;

            dV_gas  = V_gas_1 - V_gas_0;
            zrt_g   = P_cur(r) / rho_g0;
            U_gas_1 = (impU_gas0(r) + dE_gas_in(r) - P_cur(r) * dV_gas - dm_gas_eff * zrt_g) / ...
                      (1.0 + dm_gas_eff / m_gas_1);
            u_tr(r)     = U_gas_1 / m_gas_1;
            rho_eval(r) = m_gas_1 / max(V_gas_1, 0.01 * impV(r));
            V_gas_tr(r) = V_gas_1;
            m_gas_tr(r) = m_gas_1;
        else
            m_1    = max(1e-5, impM_gas0(r) + dm_gas_in(r) - dm_tot_out(r));
            dm_eff = impM_gas0(r) + dm_gas_in(r) - m_1;
            U_1    = (impU_gas0(r) + dE_gas_in(r) + Q_in(r) - dm_eff * impZrt0(r)) / ...
                     (1.0 + dm_eff / m_1);
            u_tr(r)     = U_1 / m_1;
            rho_eval(r) = m_1 / impV(r);
            V_gas_tr(r) = impV(r);
            m_gas_tr(r) = m_1;
        end
    end

    P_eos  = zeros(M, 1);
    n2Mask = ~impIsO2;
    if any(n2Mask)
        pr_n2 = FluidProperties('Nitrogen', 'From_u_rho', u_tr(n2Mask), rho_eval(n2Mask));
        P_eos(n2Mask) = pr_n2.P;
    end
    if any(impIsO2)
        pr_o2 = FluidProperties('Oxygen', 'From_u_rho', u_tr(impIsO2), rho_eval(impIsO2));
        P_eos(impIsO2) = pr_o2.P;
    end

    ZRT_eos = P_eos ./ max(rho_eval, 1e-4);
    pv_lhs  = P_cur .* V_gas_tr;
    pv_rhs  = m_gas_tr .* ZRT_eos;
    R_pv    = pv_lhs - pv_rhs;
    R_hat   = R_pv ./ max(max(P_cur .* impV, pv_rhs), 1.0);
end

%% =========================================================================
%% Port, Hydraulic & Actuator Helpers
%% =========================================================================
function rho_l_ref = getLineLiquidRefRho(fluidName)
    rho_l_ref = 1140.0;
    fl = lower(fluidName);
    if contains(fl, 'ipa') || contains(fl, 'fu')
        rho_l_ref = 786.0;
    end
end

function [P, rho] = getPortPRho(Node, portCode)
    if strcmpi(Node.Type, 'twozonetank')
        if portCode == 1 || Node.Liquid.m <= 1e-4
            P   = Node.Ullage.P;
            rho = Node.Ullage.rho;
        else
            P   = Node.Liquid.P + computeHydrostaticHead(Node);
            rho = Node.Liquid.rho;
        end
    else
        P   = Node.P;
        rho = Node.rho;
    end
end

function [P, Props] = extractPortState(Node, portCode)
    P_head = 0.0;
    if strcmpi(Node.Type, 'twozonetank')
        if portCode == 1 || Node.Liquid.m <= 1e-4
            src = Node.Ullage;
        else
            src    = Node.Liquid;
            P_head = computeHydrostaticHead(Node);
        end
    else
        src = Node;
    end
    P = src.P + P_head;
    Props.P     = P;
    Props.T     = src.T;
    Props.rho   = src.rho;
    Props.gamma = max(1.05, src.gamma);
    Props.h     = src.h;
    Props.u     = src.u;
    Props.m     = src.m;
end

function P_head = computeHydrostaticHead(Node)
    P_head = 0.0;
    if Node.D > 0.0 && Node.Liquid.V > 0.0
        h_liq  = Node.Liquid.V / (0.25 * pi * (Node.D^2));
        P_head = Node.Liquid.rho * 9.81 * h_liq;
    end
end

function flag = isLinkOneWay(L)
    flag = L.IsOneWay || strcmpi(L.Type, 'check') || strcmpi(L.Type, 'regulator') || strcmpi(L.Type, 'relief');
end

function K_lnk = computeLiquidLinkK(L, rho_eff)
    K_lnk = 0.0;
    if strcmpi(L.Type, 'pipe') && L.Zeta > 0.0
        K_lnk = L.A * sqrt(2.0 * rho_eff / L.Zeta);
    elseif L.Cv > 0.0
        K_lnk = L.Cv * 2.402e-5 * sqrt(rho_eff);
    elseif L.A > 0.0
        K_lnk = L.A * L.Cd * sqrt(2.0 * rho_eff);
    end
end

function Links = applyActuatorCommands(Links, LinkNames, LinkStates, dt)
    if isstruct(LinkStates) && isscalar(LinkStates)
        fn_cmd = fieldnames(LinkStates);
        for k = 1:numel(fn_cmd)
            raw = fn_cmd{k};
            fn  = strrep(raw, '-', '_');
            j   = find(strcmp(LinkNames, fn) | strcmp(LinkNames, raw), 1);
            if ~isempty(j)
                Links(j) = filterActuatorState(Links(j), LinkStates.(raw), dt);
            end
        end
    elseif isnumeric(LinkStates)
        for j = 1:min(numel(LinkStates), numel(Links))
            Links(j) = filterActuatorState(Links(j), LinkStates(j), dt);
        end
    end
end

function L = filterActuatorState(L, targetVal, dt)
    target = max(0.0, min(1.0, double(targetVal)));
    if L.Tau > dt
        alpha  = 1.0 - exp(-dt / L.Tau);
        new_st = L.State + alpha * (target - L.State);
        if abs(new_st - target) < 1e-4, new_st = target; end
        L.State = new_st;
    else
        L.State = target;
    end
end

function [dm_in_ull, dm_out_ull, dE_in_ull, dE_out_ull, ...
          dm_in_liq, dm_out_liq, dE_in_liq, dE_out_liq] = accumulateTwoZonePortFluxes( ...
          Nodes, LinkMap, PortMap, mdot_pos, mdot_neg, E_pos, E_neg, N_N)

    dm_in_ull  = zeros(N_N, 1); dm_out_ull = zeros(N_N, 1);
    dE_in_ull  = zeros(N_N, 1); dE_out_ull = zeros(N_N, 1);
    dm_in_liq  = zeros(N_N, 1); dm_out_liq = zeros(N_N, 1);
    dE_in_liq  = zeros(N_N, 1); dE_out_liq = zeros(N_N, 1);

    for j = 1:size(LinkMap, 1)
        u   = LinkMap(j, 1);
        d   = LinkMap(j, 2);
        u_p = PortMap(j, 1);
        d_p = PortMap(j, 2);

        if mdot_pos(j) > 0.0 || E_pos(j) > 0.0
            if u_p == 1 || (u_p == 2 && Nodes(u).Liquid.m <= 1e-4)
                dm_out_ull(u) = dm_out_ull(u) + mdot_pos(j);
                dE_out_ull(u) = dE_out_ull(u) + E_pos(j);
            elseif u_p == 2
                dm_out_liq(u) = dm_out_liq(u) + mdot_pos(j);
                dE_out_liq(u) = dE_out_liq(u) + E_pos(j);
            end

            if d_p == 1
                dm_in_ull(d) = dm_in_ull(d) + mdot_pos(j);
                dE_in_ull(d) = dE_in_ull(d) + E_pos(j);
            elseif d_p == 2
                dm_in_liq(d) = dm_in_liq(d) + mdot_pos(j);
                dE_in_liq(d) = dE_in_liq(d) + E_pos(j);
            end
        end

        if mdot_neg(j) > 0.0 || E_neg(j) > 0.0
            if d_p == 1 || (d_p == 2 && Nodes(d).Liquid.m <= 1e-4)
                dm_out_ull(d) = dm_out_ull(d) + mdot_neg(j);
                dE_out_ull(d) = dE_out_ull(d) + E_neg(j);
            elseif d_p == 2
                dm_out_liq(d) = dm_out_liq(d) + mdot_neg(j);
                dE_out_liq(d) = dE_out_liq(d) + E_neg(j);
            end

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
