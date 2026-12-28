function dydt = GIP_cowell(t, Y, CDAm)
% Objective: Propogating Burn Trajectory to Entry - Cowell's Method
% Inputs:
%   t - Time
%   Y - Current State Vector
%   CDAm - Vehicle Ballistic Factor: C_D: drag coeff
% Outputs:
%   dydt - Derivative of State Vector Y
%--------------------------------------------------------------------------
    % Physical Orbital Parameters
    mu = 3.986e14; % m^3/s^2
    J2 = 1.08263e-3; % estimate
    R_E = 6.378137e6; %m
    omega_E = 7.292115e-5; % rad/s
    
    % Decompose State Vector
    r_vec = Y(1:3);
    v_vec = Y(4:6);
    r = norm(r_vec);
    x = Y(1);
    y = Y(2);
    z = Y(3);
    
    % Calculate Altitude
    h = r - R_E;

    % Calculate Atmospheric Density w/ Stratified Exponential Atmospheric Density Model (1976 US Standard approx)
    rho = 1.225 * exp(-max(h, 0)/7200);
    
    % Calculate Acceleration due to J2 Peturbation
    peturbJ = -(3/2)*J2*mu*R_E^2/r^5;
    a_J2 = peturbJ * [x*(1-5*(z^2/r^2));
                      y*(1-5*(z^2/r^2));
                      z*(3-5*(z^2/r^2))];

    % Calculate Acceleration due to Drag
    v_rel = [v_vec(1) + omega_E*y;
             v_vec(2) - omega_E*x;
             v_vec(3)       ];
    a_drag = -0.5*rho*(CDAm)*norm(v_rel)*v_rel;
    
    % Cowell's Method
    dr = v_vec;
    dv = (-mu/r^3)*r_vec + a_J2 + a_drag;
    
    dydt = [dr; dv];
end