function outputPdf = plot_pfc_growth(caseName, runDir, times, options)
% Plot PFC growth. E7 defaults to the four times in Vignal et al., Fig. 11.
arguments
    caseName (1,1) string {mustBeMember(caseName, ["2d","3d","3d_dt025","3d_smoke"])}
    runDir (1,1) string = ""
    times (1,:) double {mustBeFinite,mustBeNonnegative} = []
    options.IsoLevel (1,1) double {mustBeReal,mustBeFinite} = 0
    options.ContactZoom (1,1) logical = false
    options.EvolutionOnly (1,1) logical = false
    options.EnergyOnly (1,1) logical = false
    options.MeanDriftOnly (1,1) logical = false
end

outputPdf = "";
is3d = caseName ~= "2d";
dualBcc = is3d && caseName ~= "3d_smoke";
if dualBcc && isempty(times)
    times = [0 100 250 500];
end
if strlength(runDir) == 0
    experimentDir = fileparts(fileparts(mfilename('fullpath')));
    resultsRoot = fullfile(experimentDir,"results","E7");
    directory = caseName;
    if caseName == "2d"
        resultsRoot = fullfile(experimentDir,"results","E5");
        if ~isfile(fullfile(resultsRoot,directory,"results.txt"))
            directory = fullfile("runs","E5_PFC_single_Nt150","repeat_1");
        end
    elseif caseName == "3d"
        directory = "3d_dual_bcc";
    elseif caseName == "3d_dt025"
        directory = "3d_dual_bcc_dt025";
    elseif caseName == "3d_smoke"
        smokeRoot = fullfile(experimentDir,"build","smoke_literature","E7");
        if isfile(fullfile(smokeRoot,directory,"results.txt"))
            resultsRoot = smokeRoot;
        end
    end
    runDir = fullfile(resultsRoot,directory);
end
reportFile = fullfile(runDir,"results.txt");
report = '';
if isfile(reportFile), report = fileread(reportFile); end
completed = ~isempty(regexp(report, '(?m)^status=complete\s*$', 'once'));
if options.EnergyOnly || options.MeanDriftOnly
    assert(dualBcc && completed,"Expected a completed E7 run in %s.",runDir);
    d = readtable(fullfile(runDir,"diagnostics.csv"));
    assert(~isempty(d) && all(d.accepted == 1),"Completed run contains no data or unaccepted steps.");
    if options.MeanDriftOnly
        outputPdf = plot_e7_mean_drift(runDir,d);
    else
        outputPdf = plot_e7_energy(runDir,d);
    end
    return;
end
if ~dualBcc
    assert(completed,"Expected a completed PFC growth run in %s.",runDir);
end
axesNames = 'xy';
magicExpected = 'PFFLD01';
if is3d
    axesNames = 'xyz';
    magicExpected = 'PFC3FD1';
end
fieldsFile = fullfile(runDir,"fields.bin");
[f,message] = fopen(fieldsFile, 'rb', 'ieee-le');
if f < 0
    if ~isempty(times) && ~isfile(fieldsFile), missing_snapshots(fieldsFile,times,[]); end
    error('pfc:SnapshotOpen','Cannot open %s. %s',fieldsFile,message);
end
cleanup = onCleanup(@() fclose(f));
magic = char(fread(f,7,'*char')');
assert(strcmp(magic,magicExpected), "Invalid density field header in %s.",fieldsFile);
nd = numel(axesNames);
n = fread(f,nd,'int32')';
assert(numel(n) == nd && all(n >= 2), "Invalid density grid dimensions in %s.",fieldsFile);
if is3d
    lengths = fread(f,nd,'double')';
    assert(numel(lengths) == nd && all(isfinite(lengths) & lengths > 0), ...
        "Invalid density grid lengths in %s.",fieldsFile);
end
header = ftell(f);
coordinates = cell(1,nd);
for d = 1:nd
    axisFile = fullfile(runDir,sprintf("grid_%s.csv",axesNames(d)));
    axisValues = readmatrix(axisFile,'NumHeaderLines',1);
    assert(isvector(axisValues) && numel(axisValues) == n(d) && all(isfinite(axisValues)), ...
        "Density grid does not match %s.",axisFile);
    coordinates{d} = axisValues(:);
    if is3d
        centers = ((0:n(d)-1)' + .5) * (lengths(d)/n(d));
        assert(max(abs(centers-coordinates{d})) <= 1e-12*max(1,lengths(d)), ...
            "Invalid cell-centered grid coordinates in %s.",axisFile);
    end
end
status = fseek(f,0,'eof');
assert(status == 0, "Cannot seek to the end of %s.",fieldsFile);
record = 12 + 8*prod(n);
payloadBytes = ftell(f)-header;
count = floor(payloadBytes/record);
savedTimes = zeros(1,count);
steps = zeros(1,count);
for j = 1:count
    assert(fseek(f,header+(j-1)*record,'bof') == 0,"Cannot seek to frame %d in %s.",j,fieldsFile);
    step = fread(f,1,'int32');
    time = fread(f,1,'double');
    assert(isscalar(step) && isscalar(time), "Incomplete frame metadata in %s.",fieldsFile);
    steps(j) = step;
    savedTimes(j) = time;
end
assert(all(steps>=0) && all(isfinite(savedTimes) & savedTimes>=0) && ...
    all(diff(steps)>0) && all(diff(savedTimes)>0), ...
    "Invalid, repeated or unordered snapshot metadata in %s.",fieldsFile);
dt = report_number(report,'tau');
if is3d && isfinite(dt) && dt > 0
    assert(all(abs(savedTimes-steps*dt) <= 8*eps(max(1,abs(savedTimes)))), ...
        "Snapshot times and step numbers disagree with tau in %s.",fieldsFile);
end
if isempty(times)
    times = savedTimes;
end
indices = zeros(size(times));
for j = 1:numel(times)
    % Match the stored physical time, allowing only floating-point roundoff.
    index = find(abs(savedTimes-times(j)) <= 8*eps(max(1,abs(times(j)))),1);
    if ~isempty(index), indices(j) = index; end
end
if any(indices == 0), missing_snapshots(fieldsFile,times(indices == 0),savedTimes); end
assert(count > 0 && (~completed || rem(payloadBytes,record) == 0), ...
    "Incomplete density snapshot in %s.",fieldsFile);
times = savedTimes(indices);
readFrame = @(j) read_density(f,header,record,n,indices(j),fieldsFile);
x = coordinates{1}; y = coordinates{2};

if is3d
    z = coordinates{3};
    if dualBcc
        stem = "density_evolution_fig11";
        if options.ContactZoom, stem = stem + "_zoom"; end
        outputPdf = next_pdf(runDir,stem);
        bcc_evolution_page(outputPdf,times,readFrame,x,y,z,lengths,report,options);
        fprintf('Saved density evolution: %s\n', outputPdf);
        if options.EvolutionOnly || ~completed, return; end
    else
        phaseplot.isosurface_page(fullfile(runDir,"density_isosurfaces.pdf"),times,readFrame, ...
            x,y,z,'PFC density isosurfaces',false,-0.15);
        slices = cell(1,numel(times));
        center = (z(1)+z(end))/2;
        for j = 1:numel(times)
            u = readFrame(j);
            % Interpolate to the center of the domain when Nz is even.
            slices{j} = (u(:,:,floor((n(3)+1)/2)) + u(:,:,ceil((n(3)+1)/2)))/2;
        end
        density_panels(fullfile(runDir,"density_center_slices.pdf"),times,x,y,slices, ...
            sprintf('PFC density at $z=%.4g$',center));
    end
    d = readtable(fullfile(runDir,"diagnostics.csv"));
    massLabel = '$m_h(t)-m_h(0)$';
    massDrift = d.mass_drift;
else
    panels = arrayfun(readFrame,1:numel(times),'UniformOutput',false);
    density_panels(fullfile(runDir,"density_snapshots.pdf"),times,x,y,panels,'PFC density');
    d = readtable(fullfile(runDir,"time_history.csv"));
    massLabel = '$|m_h(t)-m_h(0)|$';
    domain = (x(2)-x(1))*(y(2)-y(1))*n(1)*n(2);
    massDrift = domain*d.mass_error;
    % The existing 2D CSV starts at step 1. Recover the initial energy from
    % the saved field with the same directional finite differences.
    [found0,frame0] = ismember(0,savedTimes);
    assert(found0,"Missing initial snapshot.");
    u0 = read_density(f,header,record,n,frame0,fieldsFile);
    hx = x(2)-x(1); hy = y(2)-y(1);
    lap = (circshift(u0,1,2)-2*u0+circshift(u0,-1,2))/hx^2 + ...
          (circshift(u0,1,1)-2*u0+circshift(u0,-1,1))/hy^2;
    epsilon = str2double(regexp(report,'(?m)^epsilon=([^\r\n]+)','tokens','once'));
    initialEnergy = hx*hy*sum(.5*(u0+lap).^2 + .25*u0.^4 - .5*epsilon*u0.^2,'all');
    d = [table(0,initialEnergy,initialEnergy,1, ...
        'VariableNames',{'time','energy','modified_energy','accepted'}); ...
        d(:,{'time','energy','modified_energy','accepted'})];
    massDrift = [0;massDrift];
end
assert(all(d.accepted == 1), "Completed run contains unaccepted steps.");
if dualBcc
    plot_e7_energy(runDir,d);
    massPdf = fullfile(runDir,"mass_conservation.pdf");
    if ~isfile(massPdf)
        plot_e7_mean_drift(runDir,d);
    end
    if ~isfile(fullfile(runDir,"admm_residual.pdf")), plot_inner_residual(runDir); end
else
    plot_diagnostics(fullfile(runDir,"energy_mass.pdf"),d.time, ...
        {d.energy,d.modified_energy,massDrift}, ...
        {'Free energy $E_h$','Modified energy $\widetilde{E}_h$',['Mass drift ' massLabel]});
end
end

function u = read_density(f,header,record,n,j,fieldsFile)
assert(fseek(f,header+(j-1)*record+12,'bof') == 0, ...
    "Cannot seek to snapshot %d in %s.",j,fieldsFile);
flat = fread(f,prod(n),'double');
assert(numel(flat)==prod(n) && all(isfinite(flat)), ...
    "Invalid density snapshot %d in %s.",j,fieldsFile);
if numel(n)==2
    u = reshape(flat,n(2),n(1));
else
    % C++ offset is (ix*Ny+iy)*Nz+iz. meshgrid requires (iy,ix,iz).
    u = permute(reshape(flat,n(3),n(2),n(1)),[2 3 1]);
end
end

function missing_snapshots(file,times,savedTimes)
error('pfc:MissingSnapshots','Missing snapshot times t=[%s] in %s. Saved times t=[%s].', ...
    num2str(times),file,num2str(savedTimes));
end

function value = report_number(report,key)
token = regexp(report,['(?m)^' key '=([^\r\n]+)'],'tokens','once');
value = NaN;
if ~isempty(token), value = str2double(token{1}); end
end

function pdf = next_pdf(runDir,stem)
pdf = fullfile(runDir,stem + ".pdf");
version = 2;
while isfile(pdf) || isfolder(pdf)
    pdf = fullfile(runDir,stem + sprintf("_%02d.pdf",version));
    version = version + 1;
end
end

function bcc_evolution_page(pdf,times,readFrame,x,y,z,lengths,report,options)
columns = numel(times);
zoomColumn = find(times == 250,1);
assert(~options.ContactZoom || ~isempty(zoomColumn), ...
    "The contact-region inset requires the snapshot at t=250.");
spacing = lengths ./ [numel(x),numel(y),numel(z)];
Ldiag = min(lengths(1:2));
sEnd = sqrt(2)*Ldiag;
[X,Y,Z] = meshgrid([x(1)-spacing(1); x; x(end)+spacing(1)], ...
    [y(1)-spacing(2); y; y(end)+spacing(2)], ...
    [z(1)-spacing(3); z; z(end)+spacing(3)]);
s = linspace(0,sEnd,2*ceil(Ldiag/min(spacing(1:2)))+1);
zSlice = linspace(0,lengths(3),2*numel(z)+1);
[q,zq] = meshgrid(s/sqrt(2),zSlice);

% The fixed plane goes through both centers of the standard double-seed case.
seedCenters = nan(2,3);
for seed = 1:2
    token = regexp(report,sprintf('(?m)^bcc_center_%d=([^\r\n]+)',seed),'tokens','once');
    if isempty(token), continue; end
    center = sscanf(strrep(token{1},',',' '),'%f').';
    assert(numel(center) == 3 && all(isfinite(center)) && ...
        abs(center(1)-center(2)) <= 1e-12*max(lengths(1:2)), ...
        "BCC seed %d is outside the x=y slice.",seed);
    seedCenters(seed,:) = center;
end

fig = figure('Visible','off','Color','w','Position',[100 100 min(1900,max(550,390*columns)) 760]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,2,columns,'TileSpacing','compact','Padding','compact');
isoLevel = options.IsoLevel;
bounds = reshape([zeros(1,3); lengths],1,[]);
slices = cell(1,columns);
for j = 1:columns
    u = readFrame(j);
    % Periodic ghost centers bracket the physical faces on both sides.
    u = u([end,1:end,1],[end,1:end,1],[end,1:end,1]);
    ax = nexttile(layout,j);
    hasSurface = false;
    if min(u,[],'all') < isoLevel && isoLevel < max(u,[],'all')
        surfaceMesh = isosurface(X,Y,Z,u,isoLevel);
        if ~isempty(surfaceMesh.faces)
            patch(ax,surfaceMesh,'FaceColor',[.27 .51 .65],'EdgeColor','none');
            hasSurface = true;
        end
    end
    axis(ax,bounds);
    daspect(ax,[1 1 1]);
    view(ax,[-38 24]);
    set(ax,'Box','on','BoxStyle','full','FontSize',10,'TickLabelInterpreter','latex');
    camlight(ax,'headlight');
    lighting(ax,'gouraud');
    if ~hasSurface
        text(ax,.5,.56,'No level crossing','Units','normalized', ...
            'HorizontalAlignment','center','FontSize',12,'Color',[.25 .25 .25]);
    end
    title(ax,sprintf('$t=%g$',times(j)),'Interpreter','latex','FontWeight','normal','FontSize',15);

    slices{j} = interp3(X,Y,Z,u,q,q,zq,'linear');
    assert(all(isfinite(slices{j}),'all'),"Invalid interpolated density at t=%g.",times(j));
end

limits = [min(cellfun(@(u) min(u,[],'all'),slices)), max(cellfun(@(u) max(u,[],'all'),slices))];
if diff(limits) == 0, limits = limits + [-1 1]*eps(max(1,abs(limits(1)))); end
sliceAxes = gobjects(1,columns);
for j = 1:columns
    ax = nexttile(layout,columns+j);
    sliceAxes(j) = ax;
    p = pcolor(ax,s,zSlice,slices{j});
    set(p,'EdgeColor','none','FaceColor','interp');
    set(ax,'FontSize',11,'Box','on','TickLabelInterpreter','latex','YDir','normal');
    axis(ax,[0 sEnd 0 lengths(3)]);
    daspect(ax,[1 1 1]);
    clim(ax,limits);
    xlabel(ax,'$s=\sqrt{2}\,x$','Interpreter','latex');
    if j == 1, ylabel(ax,'$z$','Interpreter','latex'); end
end
colormap(fig,bone(256));
colorScale = colorbar(sliceAxes(end));
colorScale.Layout.Tile = 'east';
colorScale.TickLabelInterpreter = 'latex';
colorScale.Label.String = '$u$';
colorScale.Label.Interpreter = 'latex';
timeLabel = strjoin(compose('%g',times),', ');
caption = sprintf('Density isosurface $u=%.12g$, slice $x=y$, $t=%s$',isoLevel,timeLabel);
if options.ContactZoom
    caption = caption + ", inset at $t=250$";
end
title(layout,caption,'Interpreter','latex','FontWeight','normal','FontSize',15);

if options.ContactZoom
    midpoint = [sEnd/2 lengths(3)/2];
    if all(isfinite(seedCenters),'all')
        midpoint = [sqrt(2)*mean(seedCenters(:,1)) mean(seedCenters(:,3))];
    end
    halfWidth = report_number(report,'bcc_outer_radius');
    if ~isfinite(halfWidth) || halfWidth <= 0, halfWidth = .1*min(lengths); end
    sx = [max(0,midpoint(1)-halfWidth) min(sEnd,midpoint(1)+halfWidth)];
    zz = [max(0,midpoint(2)-halfWidth) min(lengths(3),midpoint(2)+halfWidth)];
    ax = sliceAxes(zoomColumn);
    edge = [.82 .35 .13];
    rectangle(ax,'Position',[sx(1) zz(1) diff(sx) diff(zz)], ...
        'EdgeColor',edge,'LineStyle','--','LineWidth',1.1);
    drawnow;
    panel = ax.Position;
    inset = axes(fig,'Units','normalized','Position', ...
        [panel(1)+.55*panel(3) panel(2)+.56*panel(4) .42*panel(3) .40*panel(4)]);
    p = pcolor(inset,s,zSlice,slices{zoomColumn});
    set(p,'EdgeColor','none','FaceColor','interp');
    axis(inset,[sx zz]);
    daspect(inset,[1 1 1]);
    clim(inset,limits);
    set(inset,'Box','on','XTick',[],'YTick',[],'XColor',edge,'YColor',edge,'LineWidth',1.1);
end
exportgraphics(fig,pdf,'ContentType','image','Resolution',220);
end

function density_panels(pdf,times,x,y,values,heading)
ncols = min(3,numel(times));
nrows = ceil(numel(times)/ncols);
ncols = ceil(numel(times)/nrows);
fig = figure('Visible','off','Color','w','Position',[100 100 1130 365*nrows]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,nrows,ncols,'TileSpacing','compact','Padding','compact');
range = [min(cellfun(@(u) min(u,[],'all'),values)), max(cellfun(@(u) max(u,[],'all'),values))];
if diff(range)==0, range = range + [-1,1]*eps(max(1,abs(range(1)))); end
for j = 1:numel(times)
    ax = nexttile(layout);
    phaseplot.field_panel(ax,x,y,values{j},range);
    title(ax,sprintf('$t=%g$',times(j)),'Interpreter','latex','FontWeight','normal','FontSize',16);
end
c = colorbar(ax);
c.Layout.Tile = 'east';
c.TickLabelInterpreter = 'latex';
c.Label.String = '$u_h$';
c.Label.Interpreter = 'latex';
colormap(fig,bone(256));
title(layout,heading,'Interpreter','latex','FontWeight','normal');
exportgraphics(fig,pdf,'ContentType','image','Resolution',220);
end

function pdf = plot_e7_energy(runDir,d)
pdf = fullfile(runDir,"energy_decay.pdf");
if ~isfile(pdf)
    plot_diagnostics(pdf,d.time,{d.energy,d.modified_energy}, ...
        {'Free energy $E_h$','Modified energy $\widetilde{E}_h$'});
end
end

function pdf = plot_e7_mean_drift(runDir,d)
pdf = fullfile(runDir,"mass_conservation.pdf");
plot_diagnostics(pdf,d.time,{d.mass_drift},{'Mean-density drift $m_h(t)-m_h(0)$'});
end

function plot_diagnostics(pdf,time,values,labels)
columns = numel(values);
fig = figure('Visible','off','Color','w','Position',[100 100 max(680,375*columns) 360]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,1,columns,'TileSpacing','compact','Padding','compact');
for j = 1:columns
    ax = nexttile(layout);
    plot(ax,time,values{j},'Color',[0 .35 .56],'LineWidth',1.6);
    set(ax,'FontSize',13,'LineWidth',1,'Box','on','TickLabelInterpreter','latex');
    xlabel(ax,'$t$','Interpreter','latex');
    ylabel(ax,labels{j},'Interpreter','latex');
end
exportgraphics(fig,pdf,'ContentType','vector');
end

function plot_inner_residual(runDir)
path = fullfile(runDir,"inner_history.csv");
if ~isfile(path)
    fprintf('No per-iteration PFC residual was recorded in %s.\n', runDir);
    return;
end
h = readtable(path);
assert(~isempty(h) && numel(unique(h.step)) == 1 && ...
    isequal(h.k,(0:height(h)-1)') && h.accepted(end) == 1, ...
    "Incomplete ADMM history in %s.", path);
fit = phaseplot.fit_residual_contraction(h.k,h.R_h);

fig = figure('Visible','off','Color','w','Position',[100 100 680 430]);
cleanup = onCleanup(@() close(fig));
ax = axes(fig);
hold(ax,'on');
set(ax,'FontSize',14,'LineWidth',1,'Box','on','TickLabelInterpreter','latex','YScale','log');
if ~isempty(fit.plot_indices)
    j = fit.plot_indices;
    plot(ax,h.k(j),h.R_h(j),'LineStyle','none','Marker','o','MarkerSize',5, ...
        'Color',[0 .35 .56],'MarkerFaceColor',[0 .35 .56],'DisplayName','ADMM-Search');
end
yline(ax,h.tolerance(end),':','Color',[.52 .52 .52],'HandleVisibility','off');
if ~isempty(fit.values)
    plot(ax,h.k(fit.indices),fit.values,'k--','LineWidth',1.3, ...
        'DisplayName',sprintf('$q=%.4f$',fit.q));
    fprintf('ADMM-Search at t=%g, step %d: q=%.10g (fit from k=1).\n', ...
        h.time(1),h.step(1),fit.q);
else
    fprintf('ADMM-Search at t=%g has too few positive residual points for a fit.\n',h.time(1));
end
if ~isempty(fit.plot_indices)
    legend(ax,'Location','best','Interpreter','latex');
end
xlabel(ax,'ADMM iteration $k$','Interpreter','latex');
ylabel(ax,'Residual $R_h$ (log scale)','Interpreter','latex');
title(ax,sprintf('PFC, step $%d$, $t=%g$',h.step(1),h.time(1)), ...
    'Interpreter','latex','FontWeight','normal');
exportgraphics(fig,fullfile(runDir,"admm_residual.pdf"),'ContentType','vector');
end
