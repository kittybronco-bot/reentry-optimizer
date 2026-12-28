function [c, ceq] = GIP_nonlcon(x, P0, CDAm, theta_G0)
% Objective: Reentry Targeting NonLinear Equality Constraints
% Inputs:
%   x - Design Variable Vector
%   P0 - Initial Orbital Elements
%   CDAm - Ballistic Factor
%   theta_G0 - Greenwich Sidereal Time
% Outputs:
%   c - Nonlinear Inequality Constraints
%   ceq - Nonlinear Equality Constraints
%--------------------------------------------------------------------------
    % Physical Parameters
    omega_E = 7.292115e-5; % rad/s
    R_E = 6.378137e6; % average radius of Earth m

    % Initial Time
    t0 = 0;

    % Decompose Design Variable Vector
    % RTN DeltaV
    dv0 = x(1:3);
    dv0 = dv0(:);
    % Burn Time
    t_burn = x(4);
    % Deorbiting Time
    dt = x(5);
    
    % Calculate Orbital State Vector
    Y = GIPinitial_state(t_burn, t0, P0);
    Y = Y(:);
    
    % Calculate ECI DeltaV from RTN
    dv = GIP_RTN2ECI(Y, dv0);

    % Direct 3D DeltaV on Satellite
    Y1 = [Y(1:3); Y(4:6) + dv];
 
    % Calculate Perigee Constraint
    [~, cp] = GIP_perigee(Y, dv);

    % Propogate to find new Entry State Vector w/ Cowell's Method
    odeopts = odeset('RelTol', 1e-8, 'AbsTol', 1e-9, 'Events', @GIP_entry);
    [t2, Y2, te, Ye, ~] = ode45(@(t,y) GIP_cowell(t, y, CDAm), [t_burn, t_burn + dt], Y1, odeopts);
    
    if ~isempty(te) && ~isempty(Ye)
        t_impact = te(1);
        Y_impact = Ye(1, :)';
    else
        t_impact = t2(end);
        Y_impact = Y2(end, :)';
    end

    Y_impact = Y_impact(:);

    % Calculate new Greenwich Sidereal Time
    theta_G = theta_G0 + omega_E*(t_impact - t0);
    ECEF = [cos(theta_G) sin(theta_G) 0; 
        -sin(theta_G) cos(theta_G) 0;
        0           0       1];
    % Calculate ECEF State Vector
    r_ECI = Y_impact(1:3);
    r_ECEF = ECEF*r_ECI;
    r_ECEF = r_ECEF(:);

    % Calculate NonLinear Equality Constraints
    ceq = GIP_eq(r_ECEF); 
    % Calculate NonLinear Inequality Constraints
    cineq = GIP_ineq(Y_impact);

    c = [cp; cineq];
end