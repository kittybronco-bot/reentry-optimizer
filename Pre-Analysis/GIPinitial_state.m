function Y = GIPinitial_state(t_burn, t0, P0)
% Objective: Translate orbital elements into initial state vector
% Inputs:
%   t_burn - Time of burn in the orbit
%   t0 - Initial Time
%   P0 - Initial Orbital Elements
% Outputs:
%   Y - Initial State Vector
%--------------------------------------------------------------------------
    
    % Physical Parameters
    mu = 3.986e14; % gravitational parameter (m^3/s^2)
    J2 = 1.08263e-3; % Earth's Oblateness
    R_E = 6.378137e6; % Earth's Average Radius (m)
    
    a0 = P0(1); % Semi-major axis (m) 
    e0 = P0(2); % Eccentricity 
    i0 = P0(3); % Inclination (rad) 
    Omega0 = P0(4); % RAAN (rad) 
    omega0 = P0(5); % Arg of perigee (rad) 
    M0 = P0(6); % Mean anomaly (rad) 
    
    % Account for Drift from J2 Precession
    peturb = -(3/2)*(sqrt(mu)*J2*R_E^2)/(a0^(7/2)*(1-e0^2)^2);
    Omega_dot = peturb*cos(i0);
    omega_dot = peturb*(2.5*(sin(i0)^2) - 2);
    OmegaTB = Omega0 + Omega_dot*(t_burn - t0);
    omegaTB = omega0 + omega_dot*(t_burn - t0);
    
    % FIND EQUATION FOR THIS
    n0 = sqrt(mu/a0^3);
    M_dot_J2 = 1.5*J2*n0*((R_E/(a0*(1-e0^2)))^2)*sqrt(1 - e0^2)*(1 - 1.5*sin(i0)^2);
    M_dot = n0 + M_dot_J2;
    M_tb = M0 + M_dot*(t_burn - t0);
    
    % Solve Kepler's Equation for Eccentric Anomaly
    M_guess = mod(M_tb, 2*pi);
    if M_guess < pi
        E = M_tb + e0 / 2;
    else
        E = M_tb - e0 / 2;
    end
    
    for k=1:20
        f = E - e0*sin(E) - M_tb;
        f_prime = 1 - e0*cos(E);
        dE = f/f_prime;
        E = E - dE;
        if abs(dE) < 1e-10
            break
        end
    end
    
    % Solve for True Anomaly theta
    theta = 2*atan2(sqrt(1+e0) * sin(E/2), sqrt(1-e0) * cos(E/2));
    
    % Solve for Specific Angular Momentum h
    h = sqrt(mu*a0*(1-e0^2));
    
    % Solve for Orbital Radius r
    rp = h^2/(mu*(1+e0*cos(theta))) * [cos(theta); sin(theta); 0];
    
    % Velocity Components & Speed
    vp = (mu/h)*[-sin(theta); e0+cos(theta); 0];
    
    % 3D State Transformation from perifocal to geocentric
    % w/ direction cosine rotation matrix
    R3 = @(a) [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
    R1 = @(a) [1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
    Q_pX = R3(OmegaTB) * R1(i0) * R3(omegaTB);
    r0 = Q_pX*rp;
    v0 = Q_pX*vp;
    
    Y = [r0; v0];
end