% Elizabeth Keefe Independant Grad Research Project
%% Objective: Minimize expenditure of fuel
% Constraint: Collision w. Earth at certain point
    % Nemo-200km <= R(end) <= Nemo+200km
    % Initial orbit must be stable (within parameters)
% Inputs:
    % a0 - semi-major axis of initial ellipse
    % e0 - eccentricity (orbit elongation) 
    % i0 - inclination (orbital tilt wrt Earth)
    % Omega0 - Right Ascension of Ascending Node(RAAN) orbital plan orient
    % omega0 - argument of perigee (lowest point in RAAN)
    % M0 - mean anomaly at epoch (where object is in orbit)
% Design Variables:
    % dv_R - Radial velocity impulse in local RTN frame
    % dv_T - Tangential velocity impulse in RTN frame
    % dv_N - Normal velocity impulse in RTN frame
    % t_burn - impulse location in initial orbit
    % dt - time-of-flight from burn to atmospheric entry
%% Random:
% Example: 6U CubeSAT (estimate)

% Calculate Drag Parameter from Satellite Parameters
C_D = 2.2; % LEO Coefficient of Drag
A = 0.055; % m^2 CubeSat Cross-Sectional Area
m = 12; % kg Mass of the CubeSat
CDAm = C_D*A/m;

% Random Orbital Elements
a0 = 6.778e6; % m % Semi-Major Axis
e0 = 0.001; % Eccentricity
% e0 = 0.005; % Eccentricity
i0 = deg2rad(51); % deg Inclination
Omega0 = deg2rad(120); % deg Right Ascension of the Ascending Node
omega0 = deg2rad(45); % deg Argument of Perigee
M0 = deg2rad(0); % deg Mean Anomaly
P0 = [a0, e0, i0, Omega0, omega0, M0]; % Initial State

% Calculate Sidereal Time
time = [2026, 10, 30, 12, 12, 12];
Time = datetime(time, 'Timezone', 'UTC');
theta_G0 = GIP_calcTheta_G0(Time);


%% Bounding Constraints
% Lower & Upper Bound Constraints
%      dvR   dvT   dxN   tb   dt
lb = [-300, -300, -300, 86400, 1200];
ub = [300, 300, 300, 172800, 12000];
%     m/s  m/s  m/s   %s     %s
% tb: 24 to 48 hrs
% dt: 20 to 200 minutes

B = [lb; ub]; % Bounds Matrix

%% Coarse Search
% Find Initial Design Variables for Coarse Minimum Estimate
% x0 = GIP_coarse(B, P0, CDAm, theta_G0); % Initial Design Variable Vector


%% Objective
f = @(x) norm(x(1:3)); % Magnitude of DeltaV


%% Nonlinear Constraints
nlc = @(x) GIP_nonlcon(x, P0, CDAm, theta_G0);

    
%% Optimization (sqp)
options = optimoptions('fmincon',...
    'Algorithm', 'sqp',...
    'EnableFeasibilityMode', true, ...
    'Display', 'iter', ...
    'MaxFunctionEvaluations', 9000,...
    'MaxIterations', 500,...
    'FiniteDifferenceType', 'central', ...
    'ConstraintTolerance', 1e-4);

options = optimoptions('fmincon',...
                       'Algorithm', 'sqp',...
                       'EnableFeasibilityMode', true, ...
                       'Display', 'iter', ...
                       'MaxFunctionEvaluations', 12000,...
                       'MaxIterations', 500,...
                       'FiniteDifferenceType', 'central', ...
                       'ConstraintTolerance', 1e-4);

[x_opt, fval] = fmincon(f, x0,[],[],[],[], lb, ub, nlc, options); 


%% Verification Plots
% Plot Feasibility
Iter = 0:27;
Feas = [3.789e-02, 5.165e-04, 1.669e-07, 3.751e-09, 9.343e-08, 1.580e-09, ...
        2.995e-11, 7.503e-10, 1.884e-08, 4.909e-10, 4.930e-08, 1.602e-06, ...
        1.686e-06, 8.567e-07, 4.902e-09, 4.363e-13, 9.638e-15, 2.649e-13, ...
        4.901e-12, 4.363e-11, 5.134e-11, 1.420e-10, 2.642e-11, 5.053e-14, ...
        1.548e-14, 8.327e-15, 1.139e-14, 1.022e-14];
% Plot Optimality
Opti = [1.000e+00, 2.871e+02, 3.943e-01, 2.878e-01, 2.827e-01, 1.396e-01, ...
        3.462e-02, 3.455e-02, 3.421e-02, 3.252e-02, 3.174e-02, 2.576e-02, ...
        2.590e-02, 2.610e-02, 6.590e-03, 6.393e-03, 6.346e-03, 6.117e-03, ...
        5.589e-03, 4.282e-03, 2.116e-03, 9.686e-04, 3.222e-04, 1.184e-04, ...
        1.207e-05, 3.799e-06, 1.556e-06, 7.913e-07];
% Plot deltaV?

% figure(2)
% yyaxis left
% loglog(Iter, Feas)
% ylabel('Feasibility')
% yyaxis right
% loglog(Iter, Opti)
% xlabel('Iteration')
% ylabel('Optimality')
% legend('Feasibility', 'Optimality')
% title('Fmincon Convergence')


%% Plot the Initial Path: 
% x0
% f0 = f(x0)
% [nci0, nce0] = GI
% P_nonlcon(x0, P0, CDAm, theta_G0)
fig0 = GIP_plot("Initial", x0, P0, theta_G0, CDAm);


%% Plot the Optimized Path: 
% x_opt
% f = f(x_opt)
% [nci, nce] = GIP_nonlcon(x_opt, P0, CDAm, theta_G0)
fig = GIP_plot("Optimized", x_opt, P0, theta_G0, CDAm);

