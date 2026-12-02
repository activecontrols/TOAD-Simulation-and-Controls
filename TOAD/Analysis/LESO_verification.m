addpath('Analysis\May 2 Tests\');
fileList = dir('Analysis\May 2 Tests\*.csv');
addpath('.')
addpath("Controls\LESO\")

constants6DoF = LoadTOADParams(0);

for i = 1:length(fileList)
    currentFile = fullfile(fileList(i).folder, fileList(i).name);
    flightData = readtable(currentFile);

    Data(i).Time = flightData.elapsed_time;

    Data(i).State.Pos = [flightData.state_pos_north, flightData.state_pos_west, flightData.state_pos_up];
    Data(i).State.Vel = [flightData.state_vel_north, flightData.state_vel_west, flightData.state_vel_up];
    Data(i).State.Quat = [flightData.state_q_vec_w, flightData.state_q_vec_x, flightData.state_q_vec_y, flightData.state_q_vec_z];

    Data(i).Sensors.Pre.Accel = [flightData.accel_x, flightData.accel_y, flightData.accel_z];
    Data(i).Sensors.Pre.Gyro = [flightData.gyro_roll, flightData.gyro_pitch, flightData.gyro_yaw]; 
    Data(i).Sensors.Pre.Mag = [flightData.mag_x, flightData.mag_y, flightData.mag_z];

    Data(i).Sensors.Pre.GPS_Pos = [flightData.gps_pos_north, flightData.gps_pos_west, flightData.gps_pos_up];
    Data(i).Sensors.Pre.GPS_Vel = [flightData.gps_vel_north, flightData.gps_vel_west, flightData.gps_vel_up];
    Data(i).Sensors.Pre.GPS_Stats = [flightData.gps_hor_prec, flightData.gps_ver_prec, flightData.gps_sat_count, flightData.rtk_status];

    Data(i).Sensors.Post.Accel = [flightData.filtered_accel_x, flightData.filtered_accel_y, flightData.filtered_accel_z];
    Data(i).Sensors.Post.Gyro = [flightData.filtered_gyro_x, flightData.filtered_gyro_y, flightData.filtered_gyro_z];
    Data(i).Sensors.Post.Mag = [flightData.filtered_mag_x, flightData.filtered_mag_y, flightData.filtered_mag_z];

    Data(i).Sensors.Biases.Accel = [flightData.accel_bias_x, flightData.accel_bias_y, flightData.accel_bias_z];
    Data(i).Sensors.Biases.Gyro = [flightData.gyro_bias_roll, flightData.gyro_bias_pitch, flightData.gyro_bias_yaw];
    Data(i).Sensors.Biases.Mag = [flightData.mag_bias_x, flightData.mag_bias_y, flightData.mag_bias_z];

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

    Data(i).Analysis.Inputs = [Data(i).Control.Outputs.Gimbal, Data(i).Control.Outputs.Thrust_N, Data(i).Control.Outputs.Roll_RadSec2];
    totalDim = size(Data(i).State.Quat);
    massFlow = zeros(totalDim(1), 2);
    
    Data(i).Analysis.State = [Data(i).State.Quat, Data(i).State.Pos, Data(i).State.Vel, Data(i).Sensors.Post.Gyro, massFlow];
    
    size(Data(i).Analysis.State)
    LESO_struct.gndFlag = Data(i).Flags.GND_flag;
    LESO_struct.state = Data(i).Analysis.State;
    LESO_struct.trg = 0;
    LESO_struct.u_cmd = Data(i).Analysis.Inputs;
    LESO_struct.time = Data(i).Time;
    Data(i).Analysis.Dist = arrayfun(@(gndFlag, state, trg, u_cmd, time) LESO_Sequence(gndFlag, state, trg, u_cmd, constants6DoF, time), [Data(i).Flags.GND_flag, Data(i).Analysis.State, Data(i).Analysis.State, Data(i).Analysis.Inputs, Data(i).Time]);
end
%% 
set(0, 'DefaultFigureWindowStyle', 'docked');

Index = 6;
dt = mean(diff(Data(Index).Time)); 
if dt > 0
    fs = 1 / dt;
else
    fs = 400; 
end

numFlights = length(Data);
windowSize = 256;                  
overlap = floor(windowSize * 0.9); 
nfft = 2048;                       
axisLabels = {'X-Axis', 'Y-Axis', 'Z-Axis'};

K_I = [2;2;5];



figure('Name', sprintf("LESO vs Velocity Integrator Error: Flight %d", Index));
for ax = 1:3 
    subplot(3,1,ax);
    integratorVel = Data(Index).Control.Integ.Vel(:, ax) * K_I(ax);

    
end