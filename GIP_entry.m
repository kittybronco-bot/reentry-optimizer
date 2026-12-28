function [value, isterminal, direction] = GIP_entry(t, Y)
% Objective: Stop ode45 when WGS84 geodetic altitude reaches 0 m
% Inputs:
    % t - Time vector for use in ode45
    % Y - Current State Vector
% Outputs:
%   value - difference between target altitude & WGS84 Geodetic Altitude
%   isterminal -  
%   direction - 
%--------------------------------------------------------------------------
    % Define Radius State
    r = Y(1:3);
    r = r(:);

    % Define Desired Altitude
    hT = 0;

    % Evaluate Current WGS84 Geodetic Altitude
    [~, h2] = GIP_bowring(r);
    
    % Compare Current & Desired Altitude
    value = h2 - hT;
    
    % Stop when value = 0
    isterminal = 1;

    % Stop when value isn't decreasing
    direction = -1;
end