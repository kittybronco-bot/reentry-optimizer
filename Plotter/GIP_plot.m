function fig = GIP_plot(Name, x, P0, theta_G0, CDAm)
% Objective: Plot from Initial Orbit to Landing at Point Nemo
% Input:
%   Name - Title String
%   x - Optimized Design Vector
%   P0 - Initial Orbital Elements
%   theta_G0 - Greenwich Sidereal Time
%   CDAm - Ballistic Factor
% Output:
%   fig - 3D Figure of Orbital Path
% -------------------------------------------------------------------------
    [ri, rt, ~, ~, rn] = GIP_propogate(x, P0, theta_G0, CDAm);
    % [ri, rt, rb, re, rim, rn] = GIP_propogate(x, P0, theta_G0, CDAm);

    if ~isfile('earth_topo.jpg')
        url = 'https://assets.science.nasa.gov/content/dam/science/esd/eo/images/bmng/bmng-topography-bathymetry/june/world.topo.bathy.200406.3x5400x2700.jpg';
        websave('earth_topo.jpg', url);
    end
    earth_img = imread('earth_topo.jpg');

    % fig = figure('Color', 'w', 'Name', Name);
    % hold on; grid on; axis equal;
    fig = figure('Color','k','Name', Name,'Units','pixels','Position', [100 100 1080 1350]);
    ax = axes('Parent', fig); hold(ax,'on'); grid(ax,'off'); axis(ax,'equal', 'off');
    R_E = 6.378137e6; % average radius of Earth (m)
    
    % Plot Sphere of the Earth
    [Xe, Ye, Ze] = sphere(100);
    surf(ax, R_E*Xe/1e3, R_E*Ye/1e3, R_E*Ze/1e3, 'CData', flipud(earth_img), ...
        'FaceColor', 'texturemap', 'EdgeColor', 'none', 'FaceAlpha', 1, ...
        'DisplayName', 'Earth');
    lightangle(ax, -45, 30);
    lighting(ax, 'gouraud');
    rotate3d on;

    % Plot Initial Orbit
    plot3(ax, ri(1,:)/1e3, ri(2,:)/1e3, ri(3,:)/1e3, 'Color', [0, 0, 1, 0.5], ...
         'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Initial Orbit')
    
    % Plot Target Point Nemo
    plot3(rn(1)/1e3, rn(2)/1e3, rn(3)/1e3, 'p', 'MarkerSize', 14, ...
        'MarkerFaceColor', 'y', 'DisplayName', 'Point Nemo')

    % Plot Trajectory Orbit
    plot3(rt(1,:)/1e3, rt(2,:)/1e3, rt(3,:)/1e3, '-', 'LineWidth', ...
          1, 'Color', [0.85, 0.85, 0.85], 'DisplayName', 'Reentry Arc')
    
    % NEW
    hLine = plot3(ax, nan, nan, nan, 'r-', 'Linewidth', 2.5);
    hBurn = plot3(ax, rt(1,1)/1e3, rt(2,1)/1e3, rt(3,1)/1e3, ...
                  'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    view(ax, -100, 0);
    % xlabel(ax, 'X (km)'); ylabel(ax, 'Y (km)'); zlabel(ax, 'Z (km)');
    % title(ax, 'Minimum- \DeltaV entry trajectory', 'FontSize', 18);
    set(ax, 'FontSize', 14);

    N  = size(rt,2);
    nFrames = 50;                   % ~10 s at 15 fps
    idx = round(linspace(1, N, nFrames));
    vid = VideoWriter('trajectory.mp4','MPEG-4');
    vid.FrameRate = 15; vid.Quality = 90;
    open(vid);
    for k = idx
        set(hLine,'XData',rt(1,1:k)/1e3,'YData',rt(2,1:k)/1e3,'ZData',rt(3,1:k)/1e3);
        writeVideo(vid, getframe(fig));
    end
    for k = 1:30                                          % hold final frame
        writeVideo(vid, getframe(fig));
    end
    close(vid);
    % NEW

    % % Plot Burn Point
    % plot3(rb(1)/1e3, rb(2)/1e3, rb(3)/1e3, 'go', 'MarkerSize', ...
    %       8, 'MarkerFaceColor', 'g', 'DisplayName', 'Deorbit Burn Location')

    % % Plot Reentry Point
    % plot3(re(1)/1e3, re(2)/1e3, re(3)/1e3, 'mo', 'MarkerSize', 8, ...
    %      'MarkerFaceColor', 'm', 'DisplayName', 'Atmospheric Entry')
    
    % % Plot Impact Point
    % plot3(rim(1)/1e3, rim(2)/1e3, rim(3)/1e3, 'ro', 'MarkerSize', 8, ...
    %      'MarkerFaceColor', 'r', 'DisplayName', 'Surface Impact')
    
    % xlabel('ECEF X (km)')
    % ylabel('ECEF Y (km)')
    % zlabel('ECEF Z (km)')
    % title(Name + " 3D Atmospheric Reentry Trajectory to Point Nemo")
    % legend()
    axis(ax, 'off')
    hold off
    
end