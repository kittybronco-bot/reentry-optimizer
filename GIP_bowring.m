function [phi2, h2] = GIP_bowring(r_ECEF)
% Objective: Calculate WGS84 Geodetic Altitude
% Input:
%   r_ECEF - Geodetic Orbital Radius
% Outputs:
%   phi2 - Current Geodetic Latitude
%   h2 - Current Geodetic Altitude
%--------------------------------------------------------------------------

    % Orbital Physical Parameters
    R_E = 6.378137e6; % average radius of Earth
    f = 0.0033528; % flattening WGS84
    e2 = 2*f - f^2; % First eccentricity squared
    e22 = e2 / (1-e2); % Second eccentricity squared
    b = R_E * (1-f); % Semi-minor axis
    
    % Decompose & Project Orbital Radius
    rx = r_ECEF(1);
    ry = r_ECEF(2);
    rz = r_ECEF(3);
    rp = sqrt(rx^2 + ry^2); % 2D equatorial projection
    
    % Calculate Bowring Parametric Latitude
    theta2 = atan2(rz*R_E,  rp*b);

    % Calculate Geodetic Latitude
    phi2 = atan2(rz + e22*b* (sin(theta2))^3, ...
                 rp - e2*R_E* (cos(theta2))^3);

    % Calculate Radius of Curvature in Prime Vertical
    N2 = R_E / sqrt(1 - e2*(sin(phi2))^2);

    % Calculate Geodetic Altitude
    h2 = rp*cos(phi2) + rz*sin(phi2) - N2*(1 - e2*(sin(phi2))^2);
end