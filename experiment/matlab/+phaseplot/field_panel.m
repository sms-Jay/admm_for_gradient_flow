function field_panel(ax, x, y, values, limits)
% Interpolate the periodic, cell-centered field to the physical edges.
x = x(:).';
y = y(:).';
hx = x(2) - x(1);
hy = y(2) - y(1);
[X, Y] = meshgrid([x(1)-hx, x, x(end)+hx], [y(1)-hy, y, y(end)+hy]);
values = values([end, 1:end, 1], [end, 1:end, 1]);
surface = pcolor(ax, X, Y, values);
set(surface, 'EdgeColor', 'none', 'FaceColor', 'interp');
axis(ax, [x(1)-hx/2, x(end)+hx/2, y(1)-hy/2, y(end)+hy/2]);
daspect(ax, [1, 1, 1]);
axis(ax, 'off');
clim(ax, limits);
end
