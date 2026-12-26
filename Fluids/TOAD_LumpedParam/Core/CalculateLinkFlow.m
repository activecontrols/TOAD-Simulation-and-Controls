function [mdot, isChoked, flowDir, Qdot] = CalculateLinkFlow(Link, P_up, P_down, UpProps, DownProps, dt)
% CALCULATELINKFLOW Computes mass flow rate and heat transfer for fluid & thermal links.
% Unified vectorized formulation:
% - Compressible gas dynamics (subsonic & choked) for gas-dominated flows (rho < 600 kg/m^3)
% - Incompressible hydraulic formulation with pipe friction for liquid-dominated flows
% - Dynamic dome regulator Supply Pressure Effect (SPE) and droop throttling
% - Relief valve cracking pressure (P_crack) with proportional overpressure band (Droop)
% - Exact one-way cutoff for check, regulator, relief, and IsOneWay links
% - Thermal link handling returning Qdot = G * (T_up - T_down)

    if nargin < 6 || isempty(dt), dt = 0.005; end

    N = numel(Link);
    P_up = reshape(P_up, [N, 1]);
    P_down = reshape(P_down, [N, 1]);

    % Fast-path: Native C++ MEX accelerator if available
    persistent hasMex;
    if isempty(hasMex)
        hasMex = (exist('CalculateLinkFlow_mex', 'file') == 3);
    end
    if hasMex
        [mdot, isChoked, flowDir, Qdot] = CalculateLinkFlow_mex(Link, P_up, P_down, UpProps, DownProps, dt);
        return;
    end

    % Pre-allocate outputs
    mdot     = zeros(N, 1);
    isChoked = false(N, 1);
    flowDir  = ones(N, 1);
    Qdot     = zeros(N, 1);

    % Extract link classification flags
    linkTypes   = lower({Link.Type});
    isThermal   = strcmp(linkTypes, 'thermal')';
    isRegulator = strcmp(linkTypes, 'regulator')';
    isRelief    = strcmp(linkTypes, 'relief')';
    isCheck     = strcmp(linkTypes, 'check')';
    isPipe      = strcmp(linkTypes, 'pipe')';

    %% 1. Thermal Links (Qdot = G * (T_up - T_down), mdot = 0)
    if any(isThermal)
        thIdx = find(isThermal);
        T_up_th   = [UpProps(thIdx).T]';
        T_down_th = [DownProps(thIdx).T]';
        G_vec     = [Link(thIdx).G]';
        Qdot(thIdx) = G_vec .* (T_up_th - T_down_th);
    end

    fluidIdx = find(~isThermal);
    if isempty(fluidIdx)
        return;
    end

    %% 2. Vectorized Fluid Link Hydraulics
    N_fl = numel(fluidIdx);
    P_u = P_up(fluidIdx);
    P_d = P_down(fluidIdx);

    DeltaP_Vec = P_u - P_d;
    isForward  = (DeltaP_Vec >= 0.0);
    flowDir(fluidIdx) = 2.0 * isForward - 1.0;

    P_in  = P_u .* isForward + P_d .* (~isForward);
    P_out = P_d .* isForward + P_u .* (~isForward);

    T_u_all = [UpProps(fluidIdx).T]';
    T_d_all = [DownProps(fluidIdx).T]';
    T_in    = max(T_u_all .* isForward + T_d_all .* (~isForward), 50.0);

    rho_u_all = [UpProps(fluidIdx).rho]';
    rho_d_all = [DownProps(fluidIdx).rho]';
    Rho_in    = max(rho_u_all .* isForward + rho_d_all .* (~isForward), 0.01);

    gamma_u_all = [UpProps(fluidIdx).gamma]';
    gamma_d_all = [DownProps(fluidIdx).gamma]';
    Gamma_in    = max(gamma_u_all .* isForward + gamma_d_all .* (~isForward), 1.05);

    % Extract explicit link parameters
    Cv_Vec       = [Link(fluidIdx).Cv]';
    A_Vec        = [Link(fluidIdx).A]';
    Cd_Vec       = [Link(fluidIdx).Cd]';
    Zeta_Vec     = [Link(fluidIdx).Zeta]';
    CdA_Vec      = A_Vec .* Cd_Vec;
    isReg_sub    = isRegulator(fluidIdx);
    isRelief_sub = isRelief(fluidIdx);
    isCheck_sub  = isCheck(fluidIdx);
    isPipe_sub   = isPipe(fluidIdx);

    % 2a. Dynamic Regulator Stroke & SPE Calculation (respects Cv = MaxCv * State)
    if any(isReg_sub)
        regIdx = find(isReg_sub);
        for r = 1:numel(regIdx)
            k = regIdx(r);
            L = Link(fluidIdx(k));
            P_Target      = L.P_set - L.SPE * P_u(k);
            P_Error       = P_Target - P_d(k);
            Open_Fraction = max(0.0, min(1.0, P_Error / (L.Droop + 1e-6)));
            Cv_Vec(k)     = Cv_Vec(k) * Open_Fraction;
        end
    end

    % 2a-ii. Relief Valve Cracking Pressure & Proportional Overpressure Band
    if any(isRelief_sub)
        rvIdx = find(isRelief_sub);
        for r = 1:numel(rvIdx)
            k = rvIdx(r);
            L = Link(fluidIdx(k));
            Open_Fraction = max(0.0, min(1.0, (P_u(k) - L.P_crack) / (L.Droop + 1e-6)));
            Cv_Vec(k)     = Cv_Vec(k) * Open_Fraction;
        end
    end

    % Convert Cv to equivalent CdA for gas flow: CdA = Cv * 2.402e-5 * sqrt(0.5)
    hasCv = (Cv_Vec > 0.0);
    CdA_Vec(hasCv) = Cv_Vec(hasCv) * (2.402e-5 * sqrt(0.5));

    % 2b. Flow evaluation: Gas (rho < 600 kg/m^3) vs Liquid (rho >= 600 kg/m^3)
    isGas = (Rho_in < 600.0);
    raw_mdot     = zeros(N_fl, 1);
    choked_flags = false(N_fl, 1);

    if any(isGas)
        gIdx  = find(isGas);
        P_i   = P_in(gIdx);
        P_o   = P_out(gIdx);
        T_i   = T_in(gIdx);
        rho_i = Rho_in(gIdx);
        gam   = Gamma_in(gIdx);
        cda   = CdA_Vec(gIdx);

        R_spec  = P_i ./ (rho_i .* T_i);
        PR      = min(1.0, max(0.0, P_o ./ max(P_i, 1.0)));
        PR_crit = (2.0 ./ (gam + 1.0)) .^ (gam ./ (gam - 1.0));

        is_chk = (PR <= PR_crit);
        choked_flags(gIdx) = is_chk;

        choke_term = sqrt(gam ./ (R_spec .* T_i)) .* (2.0 ./ (gam + 1.0)) .^ ((gam + 1.0) ./ (2.0 * (gam - 1.0)));
        mdot_chk   = cda .* P_i .* choke_term;

        pr_pow1  = PR .^ (2.0 ./ gam);
        pr_pow2  = PR .^ ((gam + 1.0) ./ gam);
        sub_term = sqrt(max(0.0, 2.0 .* P_i .* rho_i .* (gam ./ (gam - 1.0)) .* (pr_pow1 - pr_pow2)));
        mdot_sub = cda .* sub_term;

        raw_mdot(gIdx) = is_chk .* mdot_chk + (~is_chk) .* mdot_sub;
    end

    if any(~isGas)
        lIdx   = find(~isGas);
        dp_raw = abs(DeltaP_Vec(lIdx));
        rho_l  = Rho_in(lIdx);

        for p = 1:numel(lIdx)
            k = lIdx(p);
            if isPipe_sub(k) && Zeta_Vec(k) > 0.0
                raw_mdot(k) = A_Vec(k) * sqrt((2.0 * rho_l(p) * dp_raw(p)) / Zeta_Vec(k));
            elseif Cv_Vec(k) > 0.0
                raw_mdot(k) = Cv_Vec(k) * 2.402e-5 * sqrt(rho_l(p) * dp_raw(p));
            else
                raw_mdot(k) = CdA_Vec(k) * sqrt(2.0 * rho_l(p) * dp_raw(p));
            end
        end
    end

    % 2c. Direction & Exact One-Way Cutoff
    sign_flow = 2.0 * isForward - 1.0;
    isOneWay  = isCheck_sub | isReg_sub | isRelief_sub | logical([Link(fluidIdx).IsOneWay]');
    blocked   = isOneWay & (DeltaP_Vec <= 0.0);

    FinalMassflow = sign_flow .* raw_mdot;
    FinalMassflow(blocked) = 0.0;
    choked_flags(blocked)  = false;

    mdot(fluidIdx)     = FinalMassflow;
    isChoked(fluidIdx) = choked_flags;
end
