function [rp, cp] = GIP_perigee(Y, dv)
% Objective: Calculate Perigee Radius & Perigee Constraint
% Inputs:
%   Y - Current Orbital State Vector
%   dv - Current DeltaV Impulse on Satellite
% Outputs:
%   rp - New Perigee Radius
%   cp - Perigee Constraint: Difference between New and Desired Perigee(Impact)
%--------------------------------------------------------------------------
    % Orbital Physical Parameters
    R_E = 6.378137e6; % average radius of Earth
    mu = 3.986e14; % m^3/s^2
    
    % Decompose Initial Orbital State Vector
    r1_pre = Y(1:3);
    r1_pre = r1_pre(:);
    v1_pre = Y(4:6);
    v1_pre = v1_pre(:);
    dv = dv(:);
    
    % Direct 3D DeltaV on velocity
    v1_post = v1_pre + dv;
    r1 = norm(r1_pre);
    v1_2 = norm(v1_post)^2;
    
    % Calculate New Semi-Major Axis
    a_trans = mu/((2*mu/r1) - v1_2);
    
    % Calculate new Orbital Angular Momentum
    h_vec = cross(r1_pre, v1_post);
    h_2 = norm(h_vec)^2;
    
    % Calculate new Orbital Eccentricity
    e_2 = 1 - (h_2 / (mu*a_trans));
    e_trans = sqrt(max(0, e_2));
    
    % Calculate new Orbital Perigee Radius
    rp = a_trans*(1 - e_trans);
    
    % Calculate Difference between New Perigee & Desired Perigee
    re = R_E + 100e3;
    cp = (rp - re)/R_E;
end