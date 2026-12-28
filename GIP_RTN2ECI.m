function dv_ECI = GIP_RTN2ECI(Y_ECI, dv_RTN)
% Objective: Switch the velocity impulse from local RTN frame to ECI
% Inputs:
%   r_ECI - ECI Radius Vector
%   v_ECI - ECI Velocity Vector
%   dv_RTN - Velocity impulse in RTN Reference Frame
% Output:
%   dv_ECI - DeltaV in ECI Reference frame
% -------------------------------------------------------------------------
    % Decompose 
    r_ECI = Y_ECI(1:3);
    r_ECI = r_ECI(:);
    v_ECI = Y_ECI(4:6);
    v_ECI = v_ECI(:);
    dv_RTN = dv_RTN(:);
    
    % Define Unit Vectors in RTN Reference Frame
    uR = r_ECI / norm(r_ECI);
    uN = cross(r_ECI, v_ECI) / norm(cross(r_ECI, v_ECI));
    uT = cross(uN, uR);

    dv_ECI = [uR, uT, uN]*dv_RTN;
end