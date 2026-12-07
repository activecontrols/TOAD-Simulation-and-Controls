function abortHarness()
%% Vehicle and Pass/Fail Limits
% Vehicle limits (matches constantsASTRA and AbortCode.h)
MASS       = 1.1690;          % kg
GRAV       = 9.8015;          % m/s^2
MAX_THRUST = 16.0;            % N
MIN_THRUST = 0.25 * MAX_THRUST; % N
RTB        = 0.26;            % m
J_XY       = 0.067;           % kg*m^2
MAX_GIMBAL = deg2rad(10);     % rad
MAX_ROLL   = 5.0;             % N*m
MAX_TILT   = deg2rad(30);     % rad

% Landing velocity limits
FT2M           = 0.3048;
LAND_VZ_LIMIT  = 1.5 * FT2M;  % m/s (1.5 ft/s)
LAND_VXY_LIMIT = 1.0 * FT2M;  % m/s (1.0 ft/s)

%% Dispersions
N           = 500;
SEED        = 1;
TILT_MAX    = 5;              % deg
ALT_MAX     = 5;              % m
XY_MAX      = 0;              % m
V0_MAX      = 2;              % m/s
W0_MAX      = pi/8;           % rad/s
LAST_THRUST = MASS * GRAV;    % N
T_NOW       = 0;              % s
MAXPTS      = 100;

%% Sample Feasible Initial States
rng(SEED);
alpha_max = (RTB * MAX_THRUST * sin(MAX_GIMBAL)) / J_XY;

tilt = zeros(N,1);
q0   = zeros(N,4);
pos0 = zeros(N,3);
v0   = zeros(N,3);
w0   = zeros(N,3);

got = 0;
while got < N
    M = max(64, 2*(N - got));

    % Attitude from tilt and yaw
    t_c   = deg2rad(TILT_MAX) * rand(M,1);
    az_c  = 2*pi * rand(M,1);
    yaw_c = 2*pi * rand(M,1);
    qt = [cos(t_c/2), sin(t_c/2).*cos(az_c), sin(t_c/2).*sin(az_c), zeros(M,1)];
    a = cos(yaw_c/2); d = sin(yaw_c/2);
    q_c = [a.*qt(:,1), a.*qt(:,2)-d.*qt(:,3), a.*qt(:,3)+d.*qt(:,2), d.*qt(:,1)];

    % Position, velocity, and body rates
    pos_c = [XY_MAX*(2*rand(M,2)-1), ALT_MAX*rand(M,1)];
    dirV  = randn(M,3); v_c = V0_MAX * rand(M,1) .* (dirV ./ vecnorm(dirV,2,2));
    dirW  = randn(M,3); w_c = W0_MAX * rand(M,1) .* (dirW ./ vecnorm(dirW,2,2));

    % Peak tilt before outward angular rate is arrested
    R31 = 2*(q_c(:,2).*q_c(:,4) - q_c(:,1).*q_c(:,3));
    R32 = 2*(q_c(:,3).*q_c(:,4) + q_c(:,1).*q_c(:,2));
    b3_dot_z = R31.*w_c(:,2) - R32.*w_c(:,1);
    tilt_dot_out = min(hypot(w_c(:,1), w_c(:,2)), max(0, -b3_dot_z ./ max(sin(t_c), 1e-6)));
    theta_peak = t_c + (tilt_dot_out.^2) / (2 * alpha_max);

    % Vertical stopping distance check at max thrust
    a_z_max = (MAX_THRUST / MASS) * cos(theta_peak) - GRAV;
    z_stop  = (max(0, -v_c(:,3)).^2) ./ (2 * a_z_max);
    ok = (theta_peak < pi/2) & (a_z_max > 0) & (pos_c(:,3) >= z_stop);

    idx = find(ok);
    if isempty(idx), continue; end
    take = min(numel(idx), N - got);
    idx  = idx(1:take);
    r    = (got+1):(got+take);
    tilt(r)   = t_c(idx);
    q0(r,:)   = q_c(idx,:);
    pos0(r,:) = pos_c(idx,:);
    v0(r,:)   = v_c(idx,:);
    w0(r,:)   = w_c(idx,:);
    got = got + take;
end

%% Run Aborts
tr_t   = nan(N,MAXPTS);
tr_q   = nan(N,MAXPTS,4);
tr_pos = nan(N,MAXPTS,3);
tr_vel = nan(N,MAXPTS,3);
tr_w   = nan(N,MAXPTS,3);
tr_u   = nan(N,MAXPTS,4);
landVz  = nan(N,1);
landVxy = nan(N,1);
bad     = false(N,1);

for i = 1:N
    X0 = [q0(i,:), pos0(i,:), v0(i,:), w0(i,:), 0, 0];
    [t_i, X_i, U_i] = compute_abort_mex(T_NOW, X0, LAST_THRUST);

    if any(~isfinite(X_i(:))) || any(~isfinite(U_i(:)))
        bad(i) = true;
    end

    % First ground contact after t = 0 (or final point if never underground)
    n = numel(t_i);
    k_hit = find(X_i(2:n, 7) <= 0, 1) + 1;
    if isempty(k_hit), k_hit = n; end

    landVz(i)  = abs(X_i(k_hit, 10));
    landVxy(i) = hypot(X_i(k_hit, 8), X_i(k_hit, 9));

    tr_t(i,1:k_hit)     = t_i(1:k_hit);
    tr_q(i,1:k_hit,:)   = reshape(X_i(1:k_hit,1:4),   1, k_hit, 4);
    tr_pos(i,1:k_hit,:) = reshape(X_i(1:k_hit,5:7),   1, k_hit, 3);
    tr_vel(i,1:k_hit,:) = reshape(X_i(1:k_hit,8:10),  1, k_hit, 3);
    tr_w(i,1:k_hit,:)   = reshape(X_i(1:k_hit,11:13), 1, k_hit, 3);
    tr_u(i,1:k_hit,:)   = reshape(U_i(1:k_hit,1:4),   1, k_hit, 4);
end

%% Pass/Fail Evaluation
vel_norm   = vecnorm(tr_vel, 2, 3);
tilt_deg   = acosd(max(-1, min(1, 1 - 2*(tr_q(:,:,2).^2 + tr_q(:,:,3).^2))));
gimbal_deg = rad2deg(max(abs(tr_u(:,:,1)), abs(tr_u(:,:,2))));
thrust_N   = tr_u(:,:,3);
roll_cmd   = abs(tr_u(:,:,4));

failLandVz  = landVz  > LAND_VZ_LIMIT;
failLandVxy = landVxy > LAND_VXY_LIMIT;
failThrust  = (max(thrust_N, [], 2) > MAX_THRUST) | (min(thrust_N, [], 2) < MIN_THRUST);
failGimbal  = max(gimbal_deg, [], 2) > rad2deg(MAX_GIMBAL);
failRoll    = max(roll_cmd,   [], 2) > MAX_ROLL;
failTilt    = max(tilt_deg,   [], 2) > rad2deg(MAX_TILT);

fail = bad | failLandVz | failLandVxy | failThrust | failGimbal | failRoll | failTilt;

fprintf('\n=== Abort MC: %d runs, seed %d, %d failed (%.1f%%) ===\n', N, SEED, nnz(fail), 100*nnz(fail)/N);
fprintf('  Land |vz| > 1.5 ft/s: %d | Land v_xy > 1.0 ft/s: %d | Non-finite: %d\n', ...
    nnz(failLandVz), nnz(failLandVxy), nnz(bad));
fprintf('  Thrust: %d | Gimbal: %d | Roll: %d | Tilt: %d\n', ...
    nnz(failThrust), nnz(failGimbal), nnz(failRoll), nnz(failTilt));

%% Summary Plot
passColor = [0.15 0.68 0.20];
failColor = [0.85 0.33 0.10];
lineClr   = {[0.25 0.65 0.25 0.82], [failColor 0.36]};

figure('Name','Abort Summary','Color','w','WindowStyle','docked');
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

ax = nexttile(tl); axis(ax,'off');
text(ax,0,1,{sprintf('Runs:          %d (seed %d)', N, SEED), ...
    sprintf('Failed:        %d (%.1f%%)', nnz(fail), 100*nnz(fail)/N), ...
    sprintf('Land |vz|:     %d (> 1.5 ft/s)', nnz(failLandVz)), ...
    sprintf('Land v_xy:     %d (> 1.0 ft/s)', nnz(failLandVxy)), ...
    sprintf('Thrust limit:  %d ([%.1f, %.1f] N)', nnz(failThrust), MIN_THRUST, MAX_THRUST), ...
    sprintf('Gimbal limit:  %d (> %.0f deg)', nnz(failGimbal), rad2deg(MAX_GIMBAL)), ...
    sprintf('Roll limit:    %d (> %.1f N*m)', nnz(failRoll), MAX_ROLL), ...
    sprintf('Tilt limit:    %d (> %.0f deg)', nnz(failTilt), rad2deg(MAX_TILT)), ...
    sprintf('Non-finite:    %d', nnz(bad))}, ...
    'VerticalAlignment','top','FontName','FixedWidth','FontSize',8.5);
title(ax,'Campaign');

pairs = {landVxy/FT2M, landVz/FT2M,       'Landing v_{xy} [ft/s]', 'Landing |v_z| [ft/s]',  'Landing Velocity';
         pos0(:,3),    v0(:,3),            'Initial altitude [m]',  'Initial v_z [m/s]',     'Initial Altitude vs v_z';
         tilt*180/pi,  vecnorm(w0,2,2),    'Initial tilt [deg]',    'Initial ||w|| [rad/s]', 'Initial Tilt vs Rate'};
for k = 1:3
    ax = nexttile(tl); hold(ax,'on'); grid(ax,'on');
    scatter(ax,pairs{k,1}(~fail),pairs{k,2}(~fail),28,passColor,'filled','MarkerFaceAlpha',0.55,'DisplayName','Pass');
    scatter(ax,pairs{k,1}(fail), pairs{k,2}(fail), 28,failColor,'filled','MarkerFaceAlpha',0.85,'DisplayName','Fail');
    xlabel(ax,pairs{k,3}); ylabel(ax,pairs{k,4}); title(ax,pairs{k,5});
    if k == 1
        xline(ax,1.0,'r--','LineWidth',1.2,'DisplayName','Limit');
        yline(ax,1.5,'r--','LineWidth',1.2,'HandleVisibility','off');
        legend(ax,'Location','best');
    end
end

%% 3D Trajectory Plot
figure('Name','Abort 3D Trajectories','Color','w','WindowStyle','docked');
tl = tiledlayout(3,4,'TileSpacing','compact','Padding','compact');
dims  = {[1 2 3],[1 2],[1 3],[2 3]};
tiles = {[],4,8,12};
lbl   = {'X (North) [m]','Y (West) [m]','Z (Up) [m]'};
ttl   = {sprintf('Abort Trajectories (%d runs, %d failed)',N,nnz(fail)),'Top View','Side View','Front View'};

for a = 1:4
    if a == 1, ax = nexttile(tl,1,[3 3]); else, ax = nexttile(tl,tiles{a}); end
    hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
    for isFail = [false true]
        idx = find(fail == isFail)';
        if isempty(idx), continue; end
        c = lineClr{isFail+1};
        if a == 1
            plot3(ax,tr_pos(idx,:,1)',tr_pos(idx,:,2)',tr_pos(idx,:,3)','Color',c,'LineWidth',0.5,'HandleVisibility','off');
        else
            plot(ax,tr_pos(idx,:,dims{a}(1))',tr_pos(idx,:,dims{a}(2))','Color',c,'LineWidth',0.5,'HandleVisibility','off');
        end
    end
    if a == 1
        plot3(ax,0,0,0,'b^','MarkerFaceColor','b','MarkerSize',8,'DisplayName','Pad'); view(ax,3);
        zlabel(ax,lbl{3});
        plot3(ax,nan,nan,nan,'-','Color',passColor,'DisplayName','Passed');
        plot3(ax,nan,nan,nan,'-','Color',failColor,'DisplayName','Failed');
        legend(ax,'Location','best');
    else
        plot(ax,0,0,'b^','MarkerFaceColor','b','MarkerSize',6);
    end
    xlabel(ax,lbl{dims{a}(1)}); ylabel(ax,lbl{dims{a}(2)}); title(ax,ttl{a});
end

%% Time Histories vs Vehicle Limits
figure('Name','Abort Time Histories','Color','w','WindowStyle','docked');
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
Y    = {thrust_N, gimbal_deg, roll_cmd, tilt_deg, tr_pos(:,:,3), vel_norm};
yLbl = {'Thrust [N]', 'Max Gimbal [deg]', '|Roll| [N*m]', 'Tilt [deg]', 'Altitude [m]', '||v|| [m/s]'};
yLim = {[MIN_THRUST, MAX_THRUST], rad2deg(MAX_GIMBAL), MAX_ROLL, rad2deg(MAX_TILT), 0, []};

for k = 1:6
    ax = nexttile(tl); hold(ax,'on'); grid(ax,'on');
    for isFail = [false true]
        idx = find(fail == isFail)';
        if ~isempty(idx)
            plot(ax,tr_t(idx,:)'-T_NOW,Y{k}(idx,:)','Color',lineClr{isFail+1},'LineWidth',0.5);
        end
    end
    for lim = yLim{k}
        yline(ax,lim,'r--','LineWidth',1.5);
    end
    xlabel(ax,'Time since abort [s]'); ylabel(ax,yLbl{k}); title(ax,yLbl{k});
end
end
