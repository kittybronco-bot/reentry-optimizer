function ceq = GIP_eq(r_ECEF)
% Objective: Evaluate Reentry Targeting NonLinear Equality Constraints
% Input:
%   r_ECEF - Earth Centered, Earth Fixed Radius State Vector of Satellite
% Output:
%   ceq - Nonlinear Equality Constraints
%--------------------------------------------------------------------------
    % Decompose State Radius Vector
    rx = r_ECEF(1);
    ry = r_ECEF(2);
    
    % Define Target Values
    phiT = deg2rad(-48.8767); % Geodetic latitude of Point Nemo DEG
    LambdaT = deg2rad(-123.3933); % Geodetic longitude of Point Nemo DEG
    
    % Calculate Current Directions
    Lambda2 = atan2(ry, rx); % Geodetic Longitude
    [phi2, ~] = GIP_bowring(r_ECEF); % Geodetic Latitude & Altitude
    
    % Compare Current & Target Values
    c_lat = (phi2 - phiT);
    c_lon = atan2(sin(Lambda2 - LambdaT), cos(Lambda2 - LambdaT))*cos((phi2 + phiT)/2); % longitude
    
    ceq = [c_lat;
           c_lon];
end