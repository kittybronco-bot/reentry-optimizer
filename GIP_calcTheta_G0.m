function theta_G0 = GIP_calcTheta_G0(time)
% Objective: Calculate Greenwich Sidereal Time theta_G0
% Input:
%   time - Current Relative Time of Satellite
% Output:
%   theta_G0 =  Current Greenwich Sidereal Time
%--------------------------------------------------------------------------
    % Decompose Relative Time
    year = time.Year;
    month = time.Month;
    day = time.Day;
    hour = time.Hour;
    minute = time.Minute;
    second = time.Second;
    
    % Calculate Universal Time
    UT = hour + minute/60 + second/3600; 
    
    % Calculate Julian Day Number
    J0 = 367*year - fix(7*(year + fix((month+9)/12))/4) + fix(275*month/9) + day + 1721013.5; 
    
    % Calculate Elapsed Julian Centuries
    T0 = (J0 - 2451545)/36525;
    
    % Calculate Universal Greenwich Sidereal Time
    theta_g0 = mod(100.4606184 + 36000.77004*T0 + 0.000387933*T0^2 - 2.583e-8*T0^3, 360);
    
    % Calculate Relative Greenwich Sidereal Time % vv Earth's Daily Rotation Rate
    theta_G0 = deg2rad(mod(theta_g0 + 360.98564724*(UT/24), 360)); % Greenwich Sidereal Time
end