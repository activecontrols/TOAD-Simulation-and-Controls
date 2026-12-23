%% Table Generation Script for SKIPPER on Stand A
% Engine balance:
% 100%: 660lbf, 250psi, 1.2 OF, 3.56lbm/s, 185.6s, Cf 1.334, C* 4656
% DP_OX / Pc = 30%, DP_FU / Pc = 20%
% 50%: 330lbf, 140.7psi, 1.2OF, 1.976lbm/s, 166.6s, Cf & C* Assume constant
% DP_OX / Pc = 15%, DP_FU / Pc = 10.6%
% till I can run some CEA rq. Assume constant 95% and 85% eff values
% (already knocked down here). 
%
% Geometric parameters: D_t = 1.59", Match injector CdA's from the
% stiffness

% Define engine operating parameters (make these arrays as long as you want
% once we get the data from the Param ID script. 
Thrust = [330, 660];
Cstar = [4656, 4656];
Isp = [166.6, 185.6];
P_up = [550, 550];
A_t = pi / 4 * 1.59^2;
OF = 1.2;
g0 = 32.174;

% Values in inches squared
CdA_OX = 0.03968;
CdA_FU = 0.0516;

 % Nair I need effective values from GFSSP here
CdA_OX_Line = .1;
CdA_FU_Line = .1;
CdA_Regen = 0.02772;

% Define number of points for the tables
N = 25;
ThrustVec = linspace(Thrust(1), Thrust(end), N);

% Interpolate performance parameters across the given range
CstarVec = interp1(Thrust, Cstar, ThrustVec);
IspVec = interp1(Thrust, Isp, ThrustVec);
P_up_Vec = interp1(Thrust, P_up, ThrustVec);

%% Thrust to Pc, Pc to Mdot
mdotVec = ThrustVec ./ (IspVec);
PcVec = mdotVec .* CstarVec ./ (A_t * g0);

% Mass balance for mass flows 
mdot_OX = OF / (1 + OF) * mdotVec;
mdotFU = 1 / (1 + OF) * mdotVec;

%% Calculate OX Injector Pressure
% Oxygen density assumed isothermal for now since TCs are unreliable.
rho_OX = FluidProperties('Oxygen', 'From_P_T', PcVec * 6894.757, 90.17).rho;
rho_OX = rho_OX ./ 27680;
P_OX_Inj = PcVec + mdot_OX.^2 ./ (2 .* rho_OX .* (CdA_OX).^2 .* 12 * g0);

%% Calculate OX Valve Downstream Pressure
P_OX_Valve = P_OX_Inj + mdot_OX.^2 ./ (2 .* rho_OX .* (CdA_OX_Line).^2 .* 12 * g0);

%% Calculate OX Valve Cv 
rho_wat = 0.03609;
DP_OX_Valve = P_up_Vec - P_OX_Valve;
Cv_OX = (60 / (231 * sqrt(rho_wat))) .* mdot_OX ./ sqrt(rho_OX .* DP_OX_Valve);

%% Calculate FU Injector Pressure from OX press and Pc
rho_FU = FluidProperties('IPA', 'From_P_T', PcVec * 6894.7, 293.15).rho;
rho_FU = rho_FU / 27680;
P_FU_Inj = PcVec + mdotFU.^2 ./ (2 .* rho_FU .* (CdA_FU).^2 .* 12 * g0);

% Calculate FU Regen Inlet Press
P_FU_Regen = P_FU_Inj + mdotFU.^2 ./ (2 .* rho_FU .* (CdA_Regen).^2 .* 12 * g0);

% Calculate FU Valve Downstream Press
P_FU_Valve = P_FU_Regen + mdotFU.^2 ./ (2 .* rho_FU .* (CdA_FU_Line).^2 .* 12 * g0);

%% Calculate FU Valve Cv
DP_FU_Valve = P_up_Vec - P_FU_Valve;
Cv_FU = (60 / (231 * sqrt(rho_wat))) .* mdotFU ./ sqrt(rho_FU .* DP_FU_Valve);

%% Compute Injector Drops 
DP_OX_Inj = P_OX_Inj - PcVec;
DP_FU_Inj = P_FU_Inj - PcVec;

%% Store the throttle tables
outDir = 'Throttle Tables';
if ~exist(outDir, 'dir'), mkdir(outDir); end

writetable(table(ThrustVec', PcVec', 'VariableNames', {'Thrust', 'Pc'}), ...
    fullfile(outDir, 'Thrust_to_Pc.csv'));

writetable(table(PcVec', P_OX_Inj', 'VariableNames', {'Pc', 'P_OX_Inj'}), ...
    fullfile(outDir, 'Pc_to_OX_Inj.csv'));

writetable(table(P_OX_Inj', Cv_OX', 'VariableNames', {'P_OX_Inj', 'Cv_OX'}), ...
    fullfile(outDir, 'OX_Inj_to_OX_Cv.csv'));

writetable(table([0; DP_OX_Inj'], [0; DP_FU_Inj'], 'VariableNames', {'DP_OX_Inj', 'DP_FU_Inj'}), ...
    fullfile(outDir, 'DP_OX_to_DP_FU.csv'));

writetable(table(P_FU_Inj', Cv_FU', 'VariableNames', {'P_FU_Inj', 'Cv_FU'}), ...
    fullfile(outDir, 'FU_Inj_to_FU_Cv.csv'));








