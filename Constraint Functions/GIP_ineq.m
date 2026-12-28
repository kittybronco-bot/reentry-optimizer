function c = GIP_ineq(Y2)
% Objective: Evaluate NonLinear Inequality Constraints
% Input:
%   Y2 - Post Burn State Vector
% Output:
%   c - Nonlinear Inequality Constraint
%--------------------------------------------------------------------------
    % Physical Orbital Parameter
    omega_E = 7.292115e-5; % rad/s
    
    % Decompose State Vector
    r2 = Y2(1:3);
    r2 = r2(:);
    v2 = Y2(4:6);
    v2 = v2(:);
    v_rel = v2 - cross([0; 0; omega_E], r2);
    
    % Calculate Flight Path Angle
    Ratio = dot(r2,v_rel) / (norm(r2)*norm(v_rel));
    ratio = max(-1.0+ 1e-15, min(1.0-1e-15, Ratio));
    gamma2 = asin(ratio);
    
    % Define Entry Angle Bounds
    gamma_min = deg2rad(-10);
    gamma_max = deg2rad(-1);
    d_gamma = gamma_max - gamma_min;
    
    % Compare Current Entry Angle w/ Bounds
    c_max = (gamma2 - gamma_max)/abs(d_gamma);
    c_min = (gamma_min - gamma2)/abs(d_gamma);
    
    c = [c_max; c_min];
end