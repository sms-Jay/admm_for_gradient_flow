function spectrum = plot_mbe_coarsening(runDir, fitWindow)
% Plot the completed E4 NSS trajectory. fitWindow defaults to [T/10,T].
experimentDir = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(runDir)
    runDir = fullfile(experimentDir,'results','E4');
end
if ~isfile(fullfile(runDir,'config_used.cfg'))
    groupDir = runDir;
    runDir = phaseplot.find_e4_run(groupDir);
    if runDir == ""
        error('No completed E4 trajectory in %s (3d_nss or E4_3d_NSS_results).',groupDir);
    end
end
configFile = fullfile(runDir,'config_used.cfg');
[parentDir,caseName] = fileparts(fileparts(configFile));
pdfDir = runDir;
if ismember(string(caseName),["3d_nss","E4_3d_NSS_results"])
    pdfDir = parentDir;
end
config = fileread(configFile);
tau = setting(config,'tau');
T = setting(config,'T');
steps = round(T/tau);
if nargin < 2 || isempty(fitWindow), fitWindow = [T/10,T]; end
assert(isnumeric(fitWindow) && numel(fitWindow)==2 && all(isfinite(fitWindow)) && ...
    0 < fitWindow(1) && fitWindow(1) < fitWindow(2) && fitWindow(2) <= T, ...
    'Fit window must be two increasing positive times within the trajectory.');

logFile = fullfile(runDir,'diagnostics.csv');
d = readtable(logFile);
assert(isequal(d.step,(0:steps)') && all(d.accepted==1), ...
    'Expected %d accepted E4 steps in %s.',steps,logFile);
assert(all(isfinite([d.time,d.energy,d.modified_energy,d.W,d.mean_drift]),'all'), ...
    'Nonfinite E4 diagnostics in %s.',logFile);

addpath(fullfile(fileparts(experimentDir),'MBE','code','3d_order2','matlab'));
fieldFile = fullfile(runDir,'fields.bin');
f = read_order2_fields(fieldFile);
n = [setting(config,'Nx'),setting(config,'Ny'),setting(config,'Nz')];
assert(f.dimension==3 && isequal([f.nx,f.ny,f.nz],n), ...
    'Unexpected E4 snapshot dimensions in %s.',fieldFile);
expectedSteps = unique([0:setting(config,'snapshot_every'):steps,steps])';
assert(isequal(f.step,expectedSteps) && all(abs(f.time-tau*expectedSteps)<=16*eps(T)), ...
    'Expected E4 snapshot times [%s] in %s. Found [%s].', ...
    num2str(tau*expectedSteps'),fieldFile,num2str(f.time'));
L = [setting(config,'Lx'),setting(config,'Ly'),setting(config,'Lz')];
x = ((0:n(1)-1)+.5)*(L(1)/n(1));
y = ((0:n(2)-1)+.5)*(L(2)/n(2));
z = ((0:n(3)-1)+.5)*(L(3)/n(3));
levels = [-.025,0,.025];
colors = [.20,.40,.76; .25,.63,.30; .82,.25,.21];
% File values are stored with z contiguous. The reader returns X-Y-Z arrays.
% meshgrid and isosurface use Y-X-Z arrays.
phaseplot.isosurface_page(fullfile(pdfDir,'E4_fields.pdf'),f.time, ...
    @(j) permute(f.u{j},[2,1,3]),x,y,z,'NSS height isosurfaces',false,levels,colors);

spectrum = spectral_length(f,n,L);
writetable(spectrum,fullfile(runDir,'E4_spectral_length.csv'));
plot_energy_roughness(pdfDir,d,fitWindow);
plot_mass_length(pdfDir,d,spectrum);
changes = diff(spectrum.ell);
later = spectrum.time(1:end-1)>0 & isfinite(changes);
fprintf('E4 spectral length increased over %d of %d intervals between positive snapshot times.\n', ...
    nnz(later & changes>0),nnz(later));
fprintf('E4 maximum absolute mean drift %.6e\n',max(abs(d.mean_drift)));
end

function value = setting(config,name)
entry = regexp(config,['(?m)^',name,'=([^\r\n]+)'],'tokens','once');
assert(~isempty(entry),'Missing E4 configuration setting %s.',name);
value = str2double(entry{1});
assert(isfinite(value),'Invalid E4 configuration setting %s.',name);
end

function result = spectral_length(f,n,L)
% ell = 2*pi / <|k|>_S with S = |FFT(u-mean(u))|^2 and no zero mode.
kx = wave_numbers(n(1),L(1))';
ky = wave_numbers(n(2),L(2));
kz = reshape(wave_numbers(n(3),L(3)),1,1,[]);
k = sqrt(kx.^2+ky.^2+kz.^2);
ell = nan(size(f.time));
for j = 1:numel(f.time)
    u = f.u{j};
    power = abs(fftn(u-mean(u,'all'))).^2;
    power(1,1,1) = 0;
    firstMoment = sum(k.*power,'all');
    if firstMoment > 0
        ell(j) = 2*pi*sum(power,'all')/firstMoment;
    end
end
result = table(f.step,f.time,ell,'VariableNames',{'step','time','ell'});
end

function k = wave_numbers(n,L)
k = (2*pi/L)*ifftshift(-floor(n/2):ceil(n/2)-1);
end

function plot_energy_roughness(pdfDir,d,window)
fig = figure('Visible','off','Color','w','Position',[60,60,1500,420]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
color = [0,.35,.67];
fitMask = d.time >= window(1) & d.time <= window(2);

ax = nexttile(layout);
hold(ax,'on');
plot(ax,d.time,d.energy,'Color',color,'LineWidth',1.45,'DisplayName','$E_h$');
plot(ax,d.time,d.modified_energy,':','Color',[.63,.29,.11],'LineWidth',1.35, ...
    'DisplayName','$\widetilde{E}_h$');
if nnz(fitMask) >= 3
    fitTime = d.time(fitMask);
    p = polyfit(log(fitTime),d.energy(fitMask),1);
    plot(ax,fitTime,polyval(p,log(fitTime)),'k--','LineWidth',1.05, ...
        'DisplayName',sprintf('$a%+g\\log t$',p(1)));
    fprintf('E4 logarithmic energy fit over [%g,%g]. Slope %.6g\n',window,p(1));
end
format_axis(ax,'Free energy','Time $t$','Energy');
legend(ax,'Interpreter','latex','Location','best','Box','off');

ax = nexttile(layout);
power_fit(ax,d.time,d.energy(1)-d.energy,fitMask,color);
format_axis(ax,'Energy decrease','Time $t$ (log scale)','$E_h(0)-E_h(t)$ (log scale)');

ax = nexttile(layout);
power_fit(ax,d.time,d.W,fitMask,color);
format_axis(ax,'Roughness','Time $t$ (log scale)','$W_h$ (log scale)');

title(layout,sprintf('Fit window $t\\in[%g,%g]$',window), ...
    'Interpreter','latex','FontWeight','normal','FontSize',15);
exportgraphics(fig,fullfile(pdfDir,'E4_energy_roughness.pdf'),'ContentType','vector');
end

function power_fit(ax,t,y,fitMask,color)
valid = t > 0 & y > 0;
loglog(ax,t(valid),y(valid),'Color',color,'LineWidth',1.4,'HandleVisibility','off');
fitMask = valid & fitMask;
if nnz(fitMask) < 3, return; end
hold(ax,'on');
fitTime = t(fitMask);
p = polyfit(log(fitTime),log(y(fitMask)),1);
loglog(ax,fitTime,exp(polyval(p,log(fitTime))),'k--','LineWidth',1.15, ...
    'DisplayName',sprintf('$C t^{%.3f}$',p(1)));
legend(ax,'Interpreter','latex','Location','best','Box','off');
end

function plot_mass_length(pdfDir,d,spectrum)
fig = figure('Visible','off','Color','w','Position',[60,60,1000,420]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
color = [0,.35,.67];
ax = nexttile(layout);
plot(ax,d.time,abs(d.mean_drift),'Color',color,'LineWidth',1.4);
format_axis(ax,'Mean conservation','Time $t$','$|\bar{u}_h(t)-\bar{u}_h(0)|$');
ax = nexttile(layout);
plot(ax,spectrum.time,spectrum.ell,'o-','Color',color,'MarkerFaceColor','w','LineWidth',1.35);
format_axis(ax,'Spectral characteristic length','Time $t$','$\ell_h=2\pi/\langle |\mathbf{k}|\rangle_S$');
exportgraphics(fig,fullfile(pdfDir,'E4_mass_length.pdf'),'ContentType','vector');
end

function format_axis(ax,heading,xLabel,yLabel)
set(ax,'FontSize',13,'TickLabelInterpreter','latex','LineWidth',1,'Box','on');
title(ax,heading,'Interpreter','latex','FontWeight','normal');
xlabel(ax,xLabel,'Interpreter','latex');
ylabel(ax,yLabel,'Interpreter','latex');
end
