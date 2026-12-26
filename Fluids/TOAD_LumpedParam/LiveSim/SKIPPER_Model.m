function [Node_new, mdot_nozzle, isLit] = SKIPPER_Model(Node, Inflow, Nozzle, dt, IGN)
% SKIPPER_MODEL Quasi-steady LRE chamber model (ported from Stand A).
% Uses CEA C*(Pc, OF) lookup (getCstar, eta = 0.85) with 1st-order chamber
% filling dynamics (tau = 4 ms) when ignited & flammable, and continuous
% isentropic cold-flow / purge pressurization when unlit.

    %% 1. Combustion & Timing Properties (Stand A SKIPPER)
    Tc_hot    = 2900.0; % [K]
    gamma_hot = 1.21;
    R_hot     = 370.0;  % [J/(kg*K)]
    tau_hot   = 0.004;  % [s]
    tau_cold  = 0.020;  % [s]
    psi2Pa    = 6894.757;

    %% 2. Incoming Mass Flows & Nozzle Geometry
    mdot_ox   = max(0.0, Inflow.mdot_ox);
    mdot_fu   = max(0.0, Inflow.mdot_fu);
    mdot_n2   = max(0.0, Inflow.mdot_n2);
    mdot_prop = mdot_ox + mdot_fu;
    mdot_tot  = mdot_prop + mdot_n2;

    A_t    = Nozzle.A_throat;
    Cd     = Nozzle.Cd;
    P_back = Nozzle.P_back;
    CdA    = A_t * Cd;

    V_ch   = Node.V;
    P_curr = max(Node.P, P_back);

    %% 3. Flammability Gate & Thermodynamic Mode Selection
    OF = mdot_ox / max(mdot_fu, 1e-9);
    isFlammable = (mdot_ox > 0.01) && (mdot_fu > 0.01) && (OF >= 0.4) && (OF <= 4.0);
    isLit = isFlammable && logical(IGN);

    if isLit
        [~, cstar] = getCstar(P_curr / psi2Pa, OF);
        gamma  = gamma_hot;
        R_gas  = R_hot;
        T_new  = Tc_hot;
        tau    = tau_hot;
        Gamma  = sqrt(gamma) * (2.0 / (gamma + 1.0))^((gamma + 1.0) / (2.0 * (gamma - 1.0)));
        Pc_ss  = max(P_back, (mdot_prop * cstar) / CdA);
    else
        gamma  = 1.40;
        R_gas  = 296.8;  % [J/(kg*K)] Cold gas (N2)
        T_new  = 293.15; % [K]
        tau    = tau_cold;
        Gamma  = sqrt(gamma) * (2.0 / (gamma + 1.0))^((gamma + 1.0) / (2.0 * (gamma - 1.0)));
        cstar  = sqrt(R_gas * T_new) / Gamma;

        if mdot_tot > 1e-9
            Pc_chk    = (mdot_tot * cstar) / CdA;
            cstar_gam = cstar * Gamma;
            Pc_sub    = 0.5 * (P_back + sqrt(P_back^2 + (2.0 * (mdot_tot * cstar_gam)^2) / (CdA^2)));
            Pc_ss     = max(Pc_chk, Pc_sub);
        else
            Pc_ss = P_back;
        end
    end
    cv_gas = R_gas / (gamma - 1.0);

    %% 4. First-Order Chamber Pressure Lag Dynamics
    decay = exp(-dt / tau);
    P_new = max(P_back, P_curr * decay + Pc_ss * (1.0 - decay));

    %% 5. Continuous Choked & Subsonic Nozzle Mass Flow
    PR      = P_back / P_new;
    PR_crit = (2.0 / (gamma + 1.0))^(gamma / (gamma - 1.0));

    if P_new <= P_back
        mdot_nozzle = 0.0;
    elseif PR <= PR_crit
        mdot_nozzle = (P_new * CdA) / cstar;
    else
        phi_sub = sqrt(max(0.0, (2.0 * gamma / (gamma - 1.0)) * ...
                  (PR^(2.0 / gamma) - PR^((gamma + 1.0) / gamma)))) / Gamma;
        mdot_nozzle = ((P_new * CdA) / cstar) * phi_sub;
    end

    %% 6. Thermodynamic State Closure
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
    Node_new.m_liq = 0.0;
    Node_new.m_gas = m_new;
end
