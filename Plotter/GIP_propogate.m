function [ri_ECEF, rt_ECEF, rb_ECEF, rim_ECEF, rn_ECEF] = GIP_propogate(x_opt, P0, theta_G0, CDAm)
% function [ri_ECEF, rt_ECEF, rb_ECEF, re_ECEF, rim_ECEF, rn_ECEF] = GIP_propogate(x_opt, P0, theta_G0, CDAm)
% Objective: Propagate from Initial Orbit to landing at Point Nemo.
% Inputs:
%   x_opt - Optimized Design Vector
%   P0 - Initial Orbital Elements
%   theta_G0 - Greenwich Sidereal Time
%   CDAm - Ballistic Factor
% Outputs:
%   ri_ECEF - 3D ECEF Initial Orbit Vector
%   rt_ECEF - 3D ECEF Initial Trajectory Vector
%   rb_ECEF - 3D ECEF Burn Point Radius
%   re_ECEF - 3D ECEF Entry Point 
%   rim_ECEF - 3D ECEF Impact Point Radius
%   rn_ECEF - 3D ECEF Target Point Radius: Point Nemo
%--------------------------------------------------------------------------
    % Orbital Physical Parameters
    omega_E = 7.292115e-5; % rad/s
    R_E = 6.378137e6; % average radius of Earth
    mu = 3.986e14; % m^3/s^2

    % Decompose Optimized Design Vector
    dv_RTN = x_opt(1:3);
    dv_RTN = dv_RTN(:);
    tb_opt = x_opt(4);
    dt_opt = x_opt(5);
      
    % Calculate Initial State
    n = max(250, round(tb_opt /60));
    ti = linspace(0, tb_opt, n);
    ri_ECEF = zeros(3, length(ti));
    
    % Calculate Initial Point
    for k = 1:length(ti)
        tk = ti(k);
        Yk = GIPinitial_state(tk, 0, P0);
    
        theta_Gk = theta_G0 + omega_E*tk;
        ECEFk = [cos(theta_Gk) sin(theta_Gk) 0; 
                -sin(theta_Gk) cos(theta_Gk) 0;
                      0            0       1];
        ri_ECEF(:, k) = ECEFk*Yk(1:3);
    end
    
    % NEW
    r_b = norm(Yk(1:3));            % radius at burn, m
    v_b = norm(Yk(4:6));            % speed at burn, m/s
    a   = 1/(2/r_b - v_b^2/mu);         % semi-major axis
    T   = 2*pi*sqrt(a^3/mu);            % period, s

    % keep the last orbit before the burn
    mask = ti >= (tb_opt - T) & ti <= tb_opt;
    ri_ECEF = ri_ECEF(:, mask);
    % NEW

    % Calculate Burn Point
    Yb = GIPinitial_state(tb_opt, 0, P0);
    rb_ECI = Yb(1:3);
    vb_ECI = Yb(4:6);
    
    theta_Gb = theta_G0 + omega_E*tb_opt;
    ECEFb = [cos(theta_Gb) sin(theta_Gb) 0; 
            -sin(theta_Gb) cos(theta_Gb) 0;
                   0             0       1];
    rb_ECEF = ECEFb*rb_ECI;
    
    % Calculate Initial Trajectory Vector
    dv_ECI = GIP_RTN2ECI(Yb, dv_RTN);
    Y1 = [rb_ECI; vb_ECI + dv_ECI];
    
    odeopts = odeset('RelTol', 1e-8, 'AbsTol', 1e-9, 'Events', @GIP_entry); % ode options???
    [tt, Yt, Te, Ye, ~] = ode45(@(t,y) GIP_cowell(t, y, CDAm), [tb_opt, tb_opt + dt_opt], Y1, odeopts);
    
    rt_ECEF = zeros(3, length(tt));
    for k = 1:length(tt)
        tk = tt(k);
        theta_Gk = theta_G0 + omega_E*tk;
        ECEFt = [cos(theta_Gk) sin(theta_Gk) 0; 
               -sin(theta_Gk) cos(theta_Gk) 0;
                      0             0       1];
        rt_ECEF(:,k) = ECEFt*Yt(k, 1:3)';
    end
    
    % Calculate Entry Point
    % idx = find(sqrt(sum(Yt(:,1:3).^2, 2)) - R_E <= 120e3, 1, 'first');
    % if isempty(idx)
    %     idx_100 = 1;
    % end
    % te = tt(idx_100);
    % re_ECI = Yt(idx_100, 1:3)';
    % 
    % theta_Ge = theta_G0 + omega_E*te;
    % ECEFe = [cos(theta_Ge) sin(theta_Ge) 0;
    %         -sin(theta_Ge) cos(theta_Ge) 0;
    %               0            0         1];
    % re_ECEF = ECEFe*re_ECI;
    
    % Calculate Impact Point
    if ~isempty(Te)
        tim = Te(1);
        rim_ECI = Ye(1, 1:3)';
    else
        tim = tt(end);
        rim_ECI = Yt(end, 1:3)';
    end
    
    theta_Gim = theta_G0 + omega_E*tim;
    ECEFim = [cos(theta_Gim) sin(theta_Gim) 0;
            -sin(theta_Gim) cos(theta_Gim) 0;
                  0            0         1];
    rim_ECEF = ECEFim*rim_ECI;
    
    % Calculate Target: Point Nemo
    phiT = deg2rad(-48.8767); % Geodetic latitude of Point Nemo DEG
    LambdaT = deg2rad(-123.3933); % Geodetic longitude of Point Nemo DEG
    rn_ECEF = R_E * [cos(phiT)*cos(LambdaT);
                     cos(phiT)*sin(LambdaT);
                     sin(phiT)];
end