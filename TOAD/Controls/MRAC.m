function MRAC(A, B, ref_input, x_est, x_trg)
%%%
% Model Reference Adaptive Control
% Can replace LQR gain scheduling to adapt controls to different
% circumstances, more robust controller in general

% Uses a reference model, along with reference inputs from the computed
% trajectory, compares it to the real system dynamics with the LQR
% controller, and then uses the difference between the real and model
% dynamics to determine modified gains 
%%%

K_r = 0.01; % Gain on the reference input for true model
K_x = [];   % Gain on the output state from the true model, 4x15

u = K_r * ref_input + K_x * x_est;

A_m = A - B * k_x;

B_m = B * k_r;

%% pls work
end