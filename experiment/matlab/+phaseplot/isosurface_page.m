function isosurface_page(pdf, times, readFrame, x, y, z, heading, append, level, colors)
% readFrame returns a saved Ny-by-Nx-by-Nz cell-centered field.
frames = numel(times);
if frames == 0, return; end
x = x(:).'; y = y(:).'; z = z(:).';
hx = x(2) - x(1); hy = y(2) - y(1); hz = z(2) - z(1);
bounds = [x(1)-hx/2, x(end)+hx/2, y(1)-hy/2, y(end)+hy/2, z(1)-hz/2, z(end)+hz/2];
coordinates = {[x(1)-hx,x,x(end)+hx], [y(1)-hy,y,y(end)+hy], [z(1)-hz,z,z(end)+hz]};
initial = readFrame(1);
if nargin < 9
    level = mean(initial, 'all');
end
if nargin < 10
    palette = bone(256);
    colors = palette(165,:);
end
if size(colors,1) ~= numel(level) || size(colors,2) ~= 3
    error('Expected one RGB color per isosurface level.');
end
multiLevel = numel(level) > 1;
columns = min(3, frames);
rows = ceil(frames/columns);
columns = ceil(frames/rows);
fig = figure('Visible','off','Color','w','Position',[100 100 1200 max(440,400*rows)]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig, rows, columns, 'TileSpacing','compact','Padding','compact');
for frame = 1:frames
    if frame == 1, values = initial; else, values = readFrame(frame); end
    if ~isequal(size(values), [numel(y), numel(x), numel(z)]) || any(~isfinite(values), 'all')
        error('Expected a finite Ny-by-Nx-by-Nz volume for snapshot %d.', frame);
    end
    ax = nexttile(layout);
    if frame == 1, legendAxes = ax; end
    visible = find(min(values,[],'all') < level & level < max(values,[],'all'));
    if ~isempty(visible)
        opacity = .82;
        if multiLevel
            % An opaque surface avoids depth sorting the dense initial noise.
            opacity = 1;
            if numel(visible) > 1, opacity = .68; end
        end
        hold(ax,'on');
        padded = values([end, 1:end, 1], [end, 1:end, 1], [end, 1:end, 1]);
        surfaceOptions = {};
        if multiLevel && times(frame) == 0
            % Skip merging vertices on the initial random field.
            surfaceOptions = {'noshare'};
        end
        for k = visible(:).'
            mesh = isosurface(padded, level(k), surfaceOptions{:});
            for dimension = 1:3
                mesh.vertices(:,dimension) = interp1(coordinates{dimension},mesh.vertices(:,dimension));
            end
            patch(ax, mesh, 'FaceColor',colors(k,:), 'EdgeColor','none', 'FaceAlpha',opacity);
        end
    end
    if ~isempty(visible) || multiLevel
        axis(ax, bounds);
        daspect(ax, [1, 1, 1]);
        view(ax, [-38, 24]);
        camlight(ax, 'headlight');
        lighting(ax, 'gouraud');
        box(ax, 'on');
        set(ax,'FontSize',11,'TickLabelInterpreter','latex','XGrid','off','YGrid','off','ZGrid','off');
    else
        axis(ax, 'off');
        text(ax,.5,.5,'No crossing at this level','Units','normalized','HorizontalAlignment','center', ...
            'Interpreter','latex','FontSize',13);
    end
    title(ax,sprintf('$t=%g$',times(frame)), 'Interpreter','latex','FontWeight','normal','FontSize',14);
end
if multiLevel
    hold(legendAxes,'on');
    keys = gobjects(size(level));
    for k = 1:numel(level)
        keys(k) = plot3(legendAxes,nan,nan,nan,'s','Color',colors(k,:), ...
            'MarkerFaceColor',colors(k,:),'MarkerSize',8);
    end
    key = legend(legendAxes,keys,compose('$u_h=%g$',level),'Interpreter','latex', ...
        'Orientation','horizontal','Box','off','FontSize',14);
    key.Layout.Tile = 'north';
else
    heading = sprintf('%s, $u=%.4g$',heading,level);
end
title(layout, heading, 'Interpreter','latex','FontWeight','normal');
exportgraphics(fig, pdf, 'ContentType','image','Resolution',220,'Append',append);
end
