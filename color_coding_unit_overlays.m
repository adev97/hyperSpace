% 1. Define headings (8 points from 0 to 315 deg in 45 deg increments)
headings_deg = 0:45:315; 

% 2. Define colors in updated clockwise order
colors = [
    0.05 0.15 0.45;  % 0 deg:   Dark Blue
    0.15 0.45 0.85;  % 45 deg:  Med Blue
    0.35 0.10 0.55;  % 90 deg:  Dark Purple
    0.85 0.15 0.20;  % 135 deg: Med Red
    0.50 0.05 0.10;  % 180 deg: Dark Red
    0.98 0.55 0.55;  % 225 deg: Light Red
    0.75 0.55 0.92;  % 270 deg: Light Purple
    0.55 0.80 0.98   % 315 deg: Light Blue
    ];

color_names = {
    'Dark Blue', 'Med Blue', 'Dark Purple', 'Med Red', ...
    'Dark Red', 'Light Red', 'Light Purple', 'Light Blue'
    };

% 3. Set up figure and reference circle
figure('Color', 'w');
hold on;
axis equal off;

theta_circle = linspace(0, 2*pi, 360);
plot(cos(theta_circle), sin(theta_circle), 'Color', [0.85 0.85 0.85], 'LineWidth', 1.5);

% 4. Plot each heading ray, marker, and label
for i = 1:length(headings_deg)
    % Convert compass angle (0 = top/North, clockwise) to standard math radians
    rad = deg2rad(90 - headings_deg(i));
    x = cos(rad);
    y = sin(rad);

    % Plot heading line from center to circle edge
    plot([0 x], [0 y], 'Color', colors(i,:), 'LineWidth', 2.5);

    % Plot colored marker on the perimeter
    scatter(x, y, 120, colors(i,:), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

    % Add degree & color label slightly outside the circle
    label_str = sprintf('%d°\n(%s)', headings_deg(i), color_names{i});
    text(1.25 * x, 1.25 * y, label_str, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 9, ...
        'FontWeight', 'bold', ...
        'Color', colors(i,:));
end

xlim([-1.6 1.6]);
ylim([-1.6 1.6]);
hold off;
