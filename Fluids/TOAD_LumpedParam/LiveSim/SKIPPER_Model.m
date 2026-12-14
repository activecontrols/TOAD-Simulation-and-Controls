function [Node_new, mdot_nozzle, isLit] = SKIPPER_Model(Node, Inflow, Nozzle, dt, IGN)

%% SKIPPER_Model: Quasi-Steady LRE Chamber Model
% Uses first-order chamber pressure lag with analytical c* combustion when
% ignited & flammable, and continuous isentropic cold-flow / purge chamber
% pressurization when unlit.
%
% Inputs:
%   Node    - Struct holding current chamber state (.P, .T, .V, .m, .U, .u, etc.)
%   Inflow  - Struct with incoming flow rates (.mdot_ox, .mdot_fu, .mdot_n2)
%   Nozzle  - Struct with nozzle parameters (.A_throat, .Cd, .P_back)
%   dt      - Discrete simulation time step [s]
%   IGN     - Boolean ignition command / spark state (true/false)
%
% Outputs:
%   Node_new    - Updated chamber node state struct
%   mdot_nozzle - Mass flow rate leaving nozzle [kg/s]
%   isLit       - Boolean indicating active combustion status

    %% 1. Nominal Combustion Properties (CDR 660 lbf / 250 psi / OF 1.20)
    cstar_hot = 1299.0; % [m/s] Effective c* (eta_c* = 0.915, matches Isp=185.6 s @ 1.615 kg/s)
    Tc_hot    = 2900.0; % [K]
    gamma_hot = 1.21;   % Specific heat ratio
    R_hot     = 370.0;  % [J/(kg*K)]
    tau       = 0.05;   % [s] Chamber pressure lag constant

    %% 2. Sum Incoming Mass Flows
    mdot_ox = 0.0;
    if isfield(Inflow, 'mdot_ox'), mdot_ox = max(0.0, Inflow.mdot_ox); end
    mdot_fu = 0.0;
    if isfield(Inflow, 'mdot_fu'), mdot_fu = max(0.0, Inflow.mdot_fu); end
    mdot_n2 = 0.0;
    if isfield(Inflow, 'mdot_n2'), mdot_n2 = max(0.0, Inflow.mdot_n2); end

    mdot_prop = mdot_ox + mdot_fu;
    mdot_tot  = mdot_prop + mdot_n2;

    %% 3. Nozzle Geometry & Backpressure (honor Nozzle struct with SKIPPER defaults)
    A_t = 1.2810e-3;
    if isstruct(Nozzle) && isfield(Nozzle, 'A_throat') && Nozzle.A_throat > 0
        A_t = Nozzle.A_throat;
    end
    Cd = 0.95;
    if isstruct(Nozzle) && isfield(Nozzle, 'Cd') && Nozzle.Cd > 0
        Cd = Nozzle.Cd;
    end
    P_back = 101325.0;
    if isstruct(Nozzle) && isfield(Nozzle, 'P_back') && Nozzle.P_back > 0
        P_back = Nozzle.P_back;
    end

    %% 4. Flammability Guard & Thermodynamic Mode Selection
    OF_in = mdot_ox / max(mdot_fu, 1e-9);
    isFlammable = (mdot_ox > 0.01) && (mdot_fu > 0.01) && (OF_in >= 0.4) && (OF_in <= 4.0);
    isLit = isFlammable && logical(IGN);

    if isLit
        gamma  = gamma_hot;
        R_gas  = R_hot;
        T_new  = Tc_hot;
        cstar  = cstar_hot;
        Gamma  = sqrt(gamma) * (2.0 / (gamma + 1.0))^((gamma + 1.0) / (2.0 * (gamma - 1.0)));
    else
        gamma  = 1.40;
        R_gas  = 296.8;  % [J/(kg*K)] Cold gas (N2)
        T_new  = 293.15; % [K]
        Gamma  = sqrt(gamma) * (2.0 / (gamma + 1.0))^((gamma + 1.0) / (2.0 * (gamma - 1.0)));
        cstar  = sqrt(R_gas * T_new) / Gamma; % ~430.8 m/s physical cold-gas c*
    end
    cv_gas = R_gas / (gamma - 1.0);

    %% 5. First-Order Chamber Pressure Lag Dynamics (Choked & Subsonic Steady Target)
    V_ch = 0.001302;
    if isfield(Node, 'V') && Node.V > 0, V_ch = Node.V; end
    P_curr = P_back;
    if isfield(Node, 'P') && Node.P > 0, P_curr = Node.P; end

    CdA = A_t * Cd;
    if mdot_tot > 1e-9
        % Choked steady target: P_c = mdot_tot * cstar / (A_t * Cd)
        Pc_chk = (mdot_tot * cstar) / CdA;
        % Subsonic steady target (exact quadratic inversion for P_c >= P_back)
        % Scaled consistently by cstar * Gamma so subsonic matches choked at PR_crit
        cstar_gam = cstar * Gamma;
        Pc_sub = 0.5 * (P_back + sqrt(P_back^2 + (2.0 * (mdot_tot * cstar_gam)^2) / (CdA^2)));
        Pc_ss  = max(Pc_chk, Pc_sub);
    else
        Pc_ss = P_back;
    end

    tau_eff = max(tau, 0.02);
    decay   = exp(-dt / tau_eff);
    P_new   = max(P_back, P_curr * decay + Pc_ss * (1.0 - decay));

    %% 6. Continuous Choked & Subsonic Nozzle Mass Flow
    PR      = P_back / P_new;
    PR_crit = (2.0 / (gamma + 1.0))^(gamma / (gamma - 1.0));

    if P_new <= P_back
        mdot_nozzle = 0.0;
    elseif PR <= PR_crit
        % Choked sonic throat flow
        mdot_nozzle = (P_new * CdA) / cstar;
    else
        % Subsonic isentropic orifice flow, C0-continuous with choked branch at PR == PR_crit
        phi_sub = sqrt(max(0.0, (2.0 * gamma / (gamma - 1.0)) * ...
                  (PR^(2.0 / gamma) - PR^((gamma + 1.0) / gamma)))) / Gamma;
        mdot_nozzle = ((P_new * CdA) / cstar) * phi_sub;
    end

    %% 7. Thermodynamic State Closing
    rho_new = P_new / (R_gas * T_new);
    m_new   = rho_new * V_ch;
    u_new   = cv_gas * T_new;
    U_new   = m_new * u_new;
    h_new   = u_new + P_new / rho_new;

    Node_new       = Node;
    Node_new.V     = V_ch;
    Node_new.m     = m_new;
    Node_new.U     = U_new;
    Node_new.u     = u_new;
    Node_new.rho   = rho_new;
    Node_new.T     = T_new;
    Node_new.P     = P_new;
    Node_new.h     = h_new;
    Node_new.gamma = gamma;
    Node_new.cstar = cstar;
    Node_new.isLit = isLit;
    if isfield(Node, 'm_liq'), Node_new.m_liq = 0.0; end
    if isfield(Node, 'm_gas'), Node_new.m_gas = m_new; end
end
