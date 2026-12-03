addpath('Analysis\May 2 Tests\');
fileList = dir('Analysis\May 2 Tests\*.csv');
addpath('.');
addpath('Controls\LESO\');
addpath('Helper');

constants6DoF = LoadTOADParams(0);

numFlights = length(fileList);
Data = repmat(struct('Time', [], 'State', [], 'Sensors', [], 'Control', [], 'Flags', [], 'Analysis', []), 1, numFlights);

for i = 1:numFlights
    currentFile = fullfile(fileList(i).folder, fileList(i).name);
    flightData = readtable(currentFile);

    Data(i).Time = flightData.elapsed_time;

    Data(i).State.Pos = [flightData.state_pos_north, flightData.state_pos_west, flightData.state_pos_up];
    Data(i).State.Vel = [flightData.state_vel_north, flightData.state_vel_west, flightData.state_vel_up];
    Data(i).State.Quat = [flightData.state_q_vec_w, flightData.state_q_vec_x, flightData.state_q_vec_y, flightData.state_q_vec_z];

    Data(i).Sensors.Post.Accel = [flightData.filtered_accel_x, flightData.filtered_accel_y, flightData.filtered_accel_z];
    Data(i).Sensors.Post.Gyro = [flightData.filtered_gyro_x, flightData.filtered_gyro_y, flightData.filtered_gyro_z];
    Data(i).Sensors.Post.Mag = [flightData.filtered_mag_x, flightData.filtered_mag_y, flightData.filtered_mag_z];

    Data(i).Control.Outputs.Thrust_N = flightData.thrust_N;
    Data(i).Control.Outputs.Thrust_Perc = flightData.thrust_perc;
    Data(i).Control.Outputs.Diffy_Perc = flightData.diffy_perc;
    Data(i).Control.Outputs.Roll_RadSec2 = flightData.roll_rad_sec_squared;
    Data(i).Control.Outputs.Gimbal = [flightData.gimbal_pitch_raw, flightData.gimbal_yaw_raw];

    Data(i).Control.TRG.Pos = [flightData.target_pos_north, flightData.target_pos_west, flightData.target_pos_up];
    Data(i).Control.TRG.Vel = [flightData.velocity_target_x, flightData.velocity_target_y, flightData.velocity_target_z];
    Data(i).Control.TRG.Accel = [flightData.accel_target_x, flightData.accel_target_y, flightData.accel_target_z];
    Data(i).Control.TRG.Att = [flightData.attitude_target_0_, flightData.attitude_target_1_, flightData.attitude_target_2_, flightData.attitude_target_3_];

    Data(i).Control.Integ.Att = [flightData.attitude_integrator_x, flightData.attitude_integrator_y, flightData.attitude_integrator_z];
    Data(i).Control.Integ.Vel = [flightData.velocity_integrator_x, flightData.velocity_integrator_y, flightData.velocity_integrator_z];

    Data(i).Flags.GND_flag = flightData.GND_flag;
    Data(i).Flags.Armed = flightData.flight_armed;

    % Negative signs because of the rTB error 
    Data(i).Analysis.Inputs = [-deg2rad(flightData.gimbal_yaw_raw), -deg2rad(flightData.gimbal_pitch_raw), ...
                               Data(i).Control.Outputs.Thrust_N, Data(i).Control.Outputs.Roll_RadSec2 * constants6DoF.J(3,3)];

    nSteps = length(Data(i).Time);
    massFlow = zeros(nSteps, 2);
    Data(i).Analysis.State = [Data(i).State.Quat, Data(i).State.Pos, Data(i).State.Vel, Data(i).Sensors.Post.Gyro, massFlow];

    %% Manual iteration loop 
    clear LESO_Position LESO_Attitude;
    distLESO = zeros(6, nSteps);
    for k = 1:nSteps
        u_k = Data(i).Analysis.Inputs(k, :);
        if any(isnan(u_k))
            u_k(isnan(u_k)) = 0;
        end
        distLESO(:, k) = LESO_Sequence(Data(i).Flags.GND_flag(k), Data(i).Analysis.State(k, :), 0, u_k, constants6DoF, Data(i).Time(k));
    end
    Data(i).Analysis.Dist_LESO = distLESO;
    Data(i).Analysis.A_Dist = distLESO(1:3, :);
    Data(i).Analysis.U_Dist = distLESO(4:6, :);
end

%% Plots
set(0, 'DefaultFigureWindowStyle', 'docked');

Index = 3;
t = Data(Index).Time;
transLabels = {'X-Axis (North)', 'Y-Axis (West)', 'Z-Axis (Up)'};

figure('Name', sprintf('LESO Translational Disturbance vs Velocity Integrator: Flight %d', Index));
for ax = 1:3
    subplot(3, 1, ax);
    hold on;
    plot(t, -Data(Index).Control.Integ.Vel(:, ax), 'r', 'DisplayName', '-Vel Integrator (m/s^2)');
    plot(t, Data(Index).Analysis.A_Dist(ax, :)', 'b', 'DisplayName', 'LESO a_{dist} (m/s^2)');
    hold off;
    grid on;
    title(transLabels{ax});
    ylabel('Accel (m/s^2)');
    legend('Location', 'best');
    if ax == 3
        xlabel('Time (s)');
    end
end

% Rotational comparison in actuator trim units:
% Converts the ang. rate disturbance estimates into actuator units using
% the flight integrator gains 
K_I_att = [0.4714045, 0.4714045, 1.581139];
T_safe = max(Data(Index).Control.Outputs.Thrust_N, 1e-3);
rTB = constants6DoF.rTB;
J_diag = diag(constants6DoF.J);

lesoRotTrim = [rad2deg(J_diag(1) * Data(Index).Analysis.U_Dist(1, :)' ./ (rTB * T_safe)), ...
               rad2deg(J_diag(2) * Data(Index).Analysis.U_Dist(2, :)' ./ (rTB * T_safe)), ...
               -Data(Index).Analysis.U_Dist(3, :)'];
intRotTrim  = [rad2deg(-K_I_att(1) * Data(Index).Control.Integ.Att(:, 1)), ...
               rad2deg(-K_I_att(2) * Data(Index).Control.Integ.Att(:, 2)), ...
               K_I_att(3) * Data(Index).Control.Integ.Att(:, 3)];

rotLabels = {'Body X-Axis (Gimbal Yaw Trim)', 'Body Y-Axis (Gimbal Pitch Trim)', 'Body Z-Axis (Roll Trim)'};
rotUnits  = {'Gimbal Yaw (deg)', 'Gimbal Pitch (deg)', 'Roll Accel (rad/s^2)'};

figure('Name', sprintf('LESO Rotational Trim vs Attitude Integrator: Flight %d', Index));
for ax = 1:3
    subplot(3, 1, ax);
    hold on;
    plot(t, intRotTrim(:, ax), 'r', 'DisplayName', 'Attitude Integrator Trim');
    plot(t, lesoRotTrim(:, ax), 'b', 'DisplayName', 'LESO Actuator Trim');
    hold off;
    grid on;
    title(rotLabels{ax});
    ylabel(rotUnits{ax});
    legend('Location', 'best');
    if ax == 3
        xlabel('Time (s)');
    end
end
