function out = FluidProperties(fluid, mode, in1, in2, in3, in4)
% FLUIDPROPERTIES High-speed thermodynamic & transport property evaluation.
% Uses persistent griddedInterpolant lookup tables loaded from
% 'Fluid Properties/FluidPropertyTables.mat' (assumes cwd is TOAD_LumpedParam).
%
% Supports Nitrogen, Oxygen, and Isopropanol (IPA).
%
% Calling Signatures:
%   props = FluidProperties(fluid, 'From_u_rho', u, rho)
%   props = FluidProperties(fluid, 'From_P_T', P, T)
%   val   = FluidProperties(fluid, prop_out, in1_name, in1_val, in2_name, in2_val)
%   FluidProperties('reset') % Force-reload tables from disk

    if nargin == 1 && strcmpi(fluid, 'reset')
        clear loadFluidTables;
        out = true;
        return;
    end

    fluidLower = lower(fluid);
    if strcmp(fluidLower, 'n2') || strcmp(fluidLower, 'nitrogen')
        fluidName  = 'Nitrogen';
        isCoolProp = true;
    elseif strcmp(fluidLower, 'o2') || strcmp(fluidLower, 'lox') || strcmp(fluidLower, 'oxygen')
        fluidName  = 'Oxygen';
        isCoolProp = true;
    elseif strcmp(fluidLower, 'ipa') || strcmp(fluidLower, 'fu') || strcmp(fluidLower, 'isopropanol')
        fluidName  = 'IPA';
        isCoolProp = false;
    else
        error('FluidProperties:UnsupportedFluid', 'Unsupported fluid "%s".', fluid);
    end

    switch lower(mode)
        case 'from_u_rho'
            out = resolveFromURho(fluidName, isCoolProp, in1, in2);
        case 'from_p_t'
            out = resolveFromPT(fluidName, isCoolProp, in1, in2);
        otherwise
            if strcmpi(in1, 'P') && strcmpi(in3, 'T')
                P_eval = in2; T_eval = in4;
            elseif strcmpi(in1, 'T') && strcmpi(in3, 'P')
                T_eval = in2; P_eval = in4;
            else
                error('FluidProperties:UnsupportedPair', 'Unsupported property pair (%s, %s).', in1, in3);
            end
            props_eval = resolveFromPT(fluidName, isCoolProp, P_eval, T_eval);

            switch upper(mode)
                case {'D', 'DMASS', 'RHO', 'DENSITY'},       out = props_eval.rho;
                case {'H', 'HMASS', 'ENTHALPY'},             out = props_eval.h;
                case {'U', 'UMASS', 'INTERNAL_ENERGY'},      out = props_eval.u;
                case {'CP', 'CPMASS'},                       out = props_eval.cp;
                case {'V', 'VISCOSITY', 'MU', 'DYNAMIC_VISCOSITY'}, out = props_eval.mu;
                case {'L', 'CONDUCTIVITY', 'K', 'THERMAL_CONDUCTIVITY'}, out = props_eval.k;
                case {'P', 'PRESSURE'},                      out = props_eval.P;
                case {'T', 'TEMPERATURE'},                   out = props_eval.T;
                case {'GAMMA'},                              out = props_eval.gamma;
                otherwise
                    error('FluidProperties:UnsupportedOutput', 'Unsupported property "%s".', mode);
            end
    end
end

%% =========================================================================
%  Helper: Singleton Loader for Precomputed CoolProp Interpolant Tables
%% =========================================================================
function DB = loadFluidTables()
    persistent CachedDB
    if ~isempty(CachedDB)
        DB = CachedDB;
        return;
    end

    matFile = fullfile('Fluid Properties', 'FluidPropertyTables.mat');
    if ~isfile(matFile)
        error('FluidProperties:MissingTables', ...
            'Required table file "%s" not found. Run from TOAD_LumpedParam.', matFile);
    end

    Tbl = load(matFile);
    DB.URho_n2 = buildInterpolantSet({Tbl.URho_n2.rho_vec, Tbl.URho_n2.u_vec}, Tbl.URho_n2, {'P','T','h','cp','gamma','mu','k'});
    DB.URho_ox = buildInterpolantSet({Tbl.URho_ox.rho_vec, Tbl.URho_ox.u_vec}, Tbl.URho_ox, {'P','T','h','cp','gamma','mu','k'});
    DB.PT_n2   = buildInterpolantSet({Tbl.PT_n2.logP_vec, Tbl.PT_n2.T_vec}, Tbl.PT_n2, {'rho','u','h','cp','gamma','mu','k'});
    DB.PT_ox   = buildInterpolantSet({Tbl.PT_ox.logP_vec, Tbl.PT_ox.T_vec}, Tbl.PT_ox, {'rho','u','h','cp','gamma','mu','k'});
    CachedDB = DB;
end

function S = buildInterpolantSet(gridVecs, srcStruct, fieldList)
    S = struct();
    for k = 1:numel(fieldList)
        fn = fieldList{k};
        S.(fn) = griddedInterpolant(gridVecs, srcStruct.(fn), 'linear', 'nearest');
    end
end

%% =========================================================================
%  Helper: Resolve All Properties from (u, rho)
%% =========================================================================
function props = resolveFromURho(fluidName, isCoolProp, u, rho)
    rho = max(rho, 1e-4);

    if isscalar(u) && ~isscalar(rho), u = u .* ones(size(rho)); end
    if isscalar(rho) && ~isscalar(u), rho = rho .* ones(size(u)); end

    if isCoolProp
        DB = loadFluidTables();
        if strcmp(fluidName, 'Nitrogen')
            G = DB.URho_n2;
        else
            G = DB.URho_ox;
        end

        P     = max(G.P(rho, u), 1000.0);
        T     = max(G.T(rho, u), 60.0);
        gamma = G.gamma(rho, u);
        h     = G.h(rho, u);
        cp    = G.cp(rho, u);
        mu    = G.mu(rho, u);
        k     = G.k(rho, u);

        % Subcooled liquid Oxygen branch (CoolProp liquid datum u_sat ~ -133.8 kJ/kg)
        if strcmp(fluidName, 'Oxygen')
            isSubLOX = (u < -50000.0);
            if any(isSubLOX(:))
                u_sub   = u(isSubLOX);
                T_sub   = max(60.0, 90.0 + (u_sub + 1.33775e5) ./ 1700.0);
                rho_sub = max(1141.0 - 4.5 .* (T_sub - 90.0), 900.0);
                T(isSubLOX)     = T_sub;
                rho(isSubLOX)   = rho_sub;
                P(isSubLOX)     = 101325.0;
                h(isSubLOX)     = u_sub + 101325.0 ./ rho_sub;
                gamma(isSubLOX) = 1.41;
                mu(isSubLOX)    = 1.8e-4;
                k(isSubLOX)     = 0.15;
                cp(isSubLOX)    = 1700.0;
            end
        end
    else
        % IPA incompressible liquid analytical model
        cp_ipa = 2600.0;
        T  = max(190.0, min(400.0, 293.15 + u ./ cp_ipa));
        dT = T - 293.15;
        cp = 2570.0 + 5.2 .* dT;
        mu = 2.4e-3 .* exp(-0.025 .* max(-50.0, min(100.0, dT)));
        k  = 0.14 .* ones(size(T));
        P  = 101325.0 .* ones(size(T));
        h  = u + P ./ max(rho, 10.0);
        gamma = 1.15 .* ones(size(T));
    end

    props.P     = P;
    props.T     = T;
    props.h     = h;
    props.u     = u;
    props.rho   = rho;
    props.cp    = cp;
    props.gamma = gamma;
    props.mu    = mu;
    props.k     = k;
end

%% =========================================================================
%  Helper: Resolve All Properties from (P, T)
%% =========================================================================
function props = resolveFromPT(fluidName, isCoolProp, P, T)
    P = max(P, 1000.0);
    T = max(T, 50.0);

    if isscalar(P) && ~isscalar(T), P = P .* ones(size(T)); end
    if isscalar(T) && ~isscalar(P), T = T .* ones(size(P)); end

    if isCoolProp
        DB = loadFluidTables();
        if strcmp(fluidName, 'Nitrogen')
            G = DB.PT_n2;
        else
            G = DB.PT_ox;
        end
        logP  = log10(P);
        rho   = G.rho(logP, T);
        u     = G.u(logP, T);
        h     = G.h(logP, T);
        cp    = G.cp(logP, T);
        gamma = G.gamma(logP, T);
        mu    = G.mu(logP, T);
        k     = G.k(logP, T);

        if strcmp(fluidName, 'Oxygen')
            isSubLOX = (T <= 150.0) & (P >= 0.98e5 .* 10.^(3.9523 - 340.024 ./ max(T - 4.144, 1.0)));
            if any(isSubLOX(:))
                T_sub   = T(isSubLOX);
                rho_sub = max(1141.0 - 4.5 .* (T_sub - 90.0), 900.0);
                u_sub   = 1700.0 .* (T_sub - 90.0) - 1.33775e5;
                rho(isSubLOX)   = rho_sub;
                cp(isSubLOX)    = 1700.0;
                u(isSubLOX)     = u_sub;
                h(isSubLOX)     = u_sub + P(isSubLOX) ./ rho_sub;
                gamma(isSubLOX) = 1.41;
                mu(isSubLOX)    = 1.8e-4;
                k(isSubLOX)     = 0.15;
            end
        end
    else
        dT    = T - 293.15;
        rho   = 786.0 - 0.85 .* dT;
        cp    = 2570.0 + 5.2 .* dT;
        mu    = 2.4e-3 .* exp(-0.025 .* max(-50.0, min(100.0, dT)));
        k     = 0.14 .* ones(size(T));
        gamma = 1.15 .* ones(size(T));
        u     = cp .* dT;
        h     = u + P ./ rho;
    end

    props.P     = P;
    props.T     = T;
    props.h     = h;
    props.u     = u;
    props.rho   = rho;
    props.cp    = cp;
    props.gamma = gamma;
    props.mu    = mu;
    props.k     = k;
end
