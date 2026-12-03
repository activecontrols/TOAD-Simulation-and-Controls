clear LESO_Position LESO_Attitude;
addpath('Analysis\May 2 Tests\');
fileList = dir('Analysis\May 2 Tests\*.csv')
addpath('.')
addpath("Controls\LESO\")
addpath("Helper")


constants6DoF = LoadTOADParams(0);

for i = 1:length(fileList)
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

    Data(i).Analysis.Inputs = [Data(i).Control.Outputs.Gimbal, Data(i).Control.Outputs.Thrust_N, Data(i).Control.Outputs.Roll_RadSec2];
    totalDim = size(Data(i).State.Quat);
    massFlow = zeros(totalDim(1), 2);
    
    Data(i).Analysis.State = [Data(i).State.Quat, Data(i).State.Pos, Data(i).State.Vel, Data(i).Sensors.Post.Gyro, massFlow];
    n = size(Data(i).Analysis.State);
    for j = 1:n(1)

        
    LESO_struct(j).gndFlag = Data(i).Flags.GND_flag(j);
    LESO_struct(j).state = Data(i).Analysis.State(j, :);
    LESO_struct(j).trg = 0;
    if(isnan(Data(i).Analysis.Inputs(j, :)))
    LESO_struct(j).u_cmd = Data(i).Analysis.Inputs(j, :);
    else
        LESO_struct(j).u_cmd = [0,0,0,0];
    end
    LESO_struct(j).time = Data(i).Time(j);
    end

    % disp(LESO_struct(floor(j/2)).gndFlag)
    % size([Data(i).Flags.GND_flag, Data(i).Analysis.State, Data(i).Analysis.State, Data(i).Analysis.Inputs, Data(i).Time])

    % arrayfun(@(leso_inp) disp(leso_inp.state), LESO_struct);

  
    % arrayfun(@(leso_inp) LESO_Position(leso_inp.gndFlag, leso_inp.state, leso_inp.trg, leso_inp.u_cmd, L_Thrust, constants6DoF, leso_inp.time)', LESO_struct, 'UniformOutput',false);
    % LESO_Position(LESO_struct.gndFlag, LESO_struct.state, LESO_struct.trg, LESO_struct.u_cmd, L_Thrust, constants6DoF, LESO_struct.time);
    % LESO_Attitude(LESO_struct.gndFlag, LESO_struct.state, LESO_struct.trg, LESO_struct.u_cmd, L_Att, constants6DoF, LESO_struct.time);
    [Data(i).Analysis.A_Dist_x, Data(i).Analysis.A_Dist_y, Data(i).Analysis.A_Dist_z] =  arrayfun(@(leso_inp) leso_pos_transpose(leso_inp, constants6DoF) , LESO_struct);
    [Data(i).Analysis.U_Dist_x, Data(i).Analysis.U_Dist_y, Data(i).Analysis.U_Dist_z] =  arrayfun(@(leso_inp) leso_att_transpose(leso_inp, constants6DoF), LESO_struct);

    Data(i).Analysis.A_Dist = [Data(i).Analysis.A_Dist_x; Data(i).Analysis.A_Dist_y; Data(i).Analysis.A_Dist_z];
    Data(i).Analysis.U_Dist = [Data(i).Analysis.U_Dist_x; Data(i).Analysis.U_Dist_y; Data(i).Analysis.U_Dist_z];
   
end
%% 
set(0, 'DefaultFigureWindowStyle', 'docked');

Index = 5;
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

    LESO_vec = Data(Index).Analysis.A_Dist(ax, :)';
   
    hold on;
    plot(integratorVel, 'r', 'DisplayName', 'Integrator')
    plot(LESO_vec, 'b', 'DisplayName', 'LESO')
    hold off;
    legend('Location', 'best');
end




function [x, y, z]= leso_pos_transpose(leso_inp, constants6DoF)
L_Thrust = constants6DoF.L_Thrust;
a_dist = LESO_Position(leso_inp.gndFlag, leso_inp.state, leso_inp.trg, leso_inp.u_cmd, L_Thrust, constants6DoF, leso_inp.time);

x = a_dist(1);
y = a_dist(2);
z = a_dist(3);

end

function [x, y, z]= leso_att_transpose(leso_inp, constants6DoF)
L_Att = constants6DoF.L_Att;
a_dist = LESO_Attitude(leso_inp.gndFlag, leso_inp.state, leso_inp.trg, leso_inp.u_cmd, L_Att, constants6DoF, leso_inp.time);

x = a_dist(1);
y = a_dist(2);
z = a_dist(3);

end