function [x_best] = GIP_coarse(B, P0, CDAm, theta_G0)
% Objective: Find Coarse Minimum DeltaV Location from Initial State Vector
% Inputs:
%   x - Guess Design Variable Vector
%   P0 - Initial Orbital Elements
%   CDAm - Ballistic Factor
%   theta_G0 - Greenwich Sidereal Time
% Outputs:
%   x_best - Best Coarse Design Variable Vector
%--------------------------------------------------------------------------
    R_E = 6.378137e6; % average radius of Earth

    % Unpack the bounds
    lb = B(1, :);
    ub = B(2, :);

    % Define Search Grid
    dvR = 0;
    dvT_grid = linspace(lb(1), -100, 24); % WHY
    dvN = 0;
    tb_grid = linspace(lb(4), ub(4), 288); % WHY
    dt_grid = linspace(lb(5), ub(5), 40);  % WHY
    
    % Initialize Search Variables
    x0_best = [];
    err_best = Inf;
    
    % Evaluate Coarse DeltaV Deorbit over Orbit
    for tb = tb_grid

        % Define Next State Vector
        Y_burn = GIPinitial_state(tb, 0, P0);

        for dvT = dvT_grid
            % Define Next DeltaV
            dv = [dvR, dvT, dvN];
            dv_vec = GIP_RTN2ECI(Y_burn, dv);
            dv_vec = dv_vec(:);

            [rp, ~] = GIP_perigee(Y_burn, dv_vec);
            hp = (rp - R_E);

            if hp >= 40e3 && hp <= 95e3
                for dt = dt_grid
                    % Evaluate Constraint Outputs w/ Next Design Vector
                    x_test = [dv, tb, dt];
                   
                    % Check If Design Variables Satisfy Constraints
                    [c, ceq] = GIP_nonlcon(x_test, P0, CDAm, theta_G0);
                    err = 100* norm(ceq) + sum(max(0, c).^2);
                    
                    % Choose Best Constraint over Orbital Grid
                    if err < err_best
                        err_best = err;
                        x0_best = x_test;
                    end
               end
            end
        end
    end
    
    x_best = x0_best;
end