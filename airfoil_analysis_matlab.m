%% ============================================================
%  CFD Airfoil Analysis — MATLAB Implementation
%  NACA 4-digit Airfoil: Aerodynamic Performance & Visualization
%  ============================================================
%  Author : Aerospace Engineering Portfolio Project
%  Tools  : MATLAB R2022b+
%  Run    : airfoil_analysis_matlab.m
%  ============================================================

clear; clc; close all;

%% ── Aesthetic settings ──────────────────────────────────────
set(groot, 'DefaultAxesFontName',  'Consolas');
set(groot, 'DefaultAxesFontSize',  11);
set(groot, 'DefaultLineLineWidth', 2);
BG   = [0.051 0.067 0.090];   % #0d1117
AX   = [0.086 0.106 0.133];   % #161b22
TXT  = [0.902 0.929 0.953];   % #e6edf3
GRID = [0.129 0.149 0.176];   % #21262d

colors = [0.345 0.647 1.000;   % blue  — NACA 2412
          0.969 0.506 0.400;   % red   — NACA 0012
          0.247 0.729 0.314;   % green — NACA 4412
          0.824 0.659 1.000];  % purple— NACA 6412

airfoils = {'2412','0012','4412','6412'};
alpha_range = linspace(-6, 20, 80);

%% ════════════════════════════════════════════════════════════
%  FUNCTION DEFINITIONS  (nested at end of file)
%% ════════════════════════════════════════════════════════════

%% ── 1. Geometry Plot ─────────────────────────────────────────
fig1 = styled_figure(BG);
ax1  = styled_axes(gca, AX, TXT, GRID);
hold on;
for k = 1:length(airfoils)
    [xu,yu,xl,yl] = naca4_geom(airfoils{k}, 200);
    plot(xu, yu, 'Color', colors(k,:), 'DisplayName', ['NACA ' airfoils{k}]);
    plot(xl, yl, 'Color', colors(k,:), 'HandleVisibility','off');
    patch([xu; flipud(xl)], [yu; flipud(yl)], colors(k,:), ...
          'FaceAlpha',0.12,'EdgeColor','none');
end
axis equal; grid on;
xlabel('x/c'); ylabel('y/c');
title('NACA Airfoil Geometry Comparison','Color',TXT,'FontWeight','bold');
legend('show','Location','northeast','TextColor',TXT,'EdgeColor',GRID,'Color',AX);
saveFig(fig1, '../results/matlab_01_geometry.png');

%% ── 2. Aerodynamic Polars ─────────────────────────────────────
Cl_all = zeros(length(airfoils), length(alpha_range));
Cd_all = zeros(size(Cl_all));
LD_all = zeros(size(Cl_all));

for k = 1:length(airfoils)
    for i = 1:length(alpha_range)
        [Cl, Cd] = aero_coeff(airfoils{k}, alpha_range(i), 3e6);
        Cl_all(k,i) = Cl;
        Cd_all(k,i) = Cd;
        LD_all(k,i) = Cl/Cd;
    end
end

fig2 = styled_figure(BG);
subplot(1,3,1); ax = styled_axes(gca,AX,TXT,GRID);
hold on; grid on;
for k=1:length(airfoils)
    plot(alpha_range, Cl_all(k,:),'Color',colors(k,:),'DisplayName',['NACA ' airfoils{k}]);
end
xlabel('α (deg)'); ylabel('Cl');
title('Cl vs α','Color',TXT,'FontWeight','bold');
legend('show','TextColor',TXT,'EdgeColor',GRID,'Color',AX,'FontSize',8);

subplot(1,3,2); styled_axes(gca,AX,TXT,GRID);
hold on; grid on;
for k=1:length(airfoils)
    plot(Cd_all(k,:), Cl_all(k,:),'Color',colors(k,:));
end
xlabel('Cd'); ylabel('Cl');
title('Drag Polar','Color',TXT,'FontWeight','bold');

subplot(1,3,3); styled_axes(gca,AX,TXT,GRID);
hold on; grid on;
for k=1:length(airfoils)
    plot(alpha_range, LD_all(k,:),'Color',colors(k,:));
end
xlabel('α (deg)'); ylabel('L/D');
title('L/D vs α','Color',TXT,'FontWeight','bold');
sgtitle('Aerodynamic Performance Polars','Color',TXT,'FontWeight','bold','FontSize',13);
saveFig(fig2, '../results/matlab_02_polars.png');

%% ── 3. Pressure Distribution ─────────────────────────────────
alphas_cp = [0, 4, 8, 12];
cmap_cp   = cool(length(alphas_cp));
fig3 = styled_figure(BG);
ax3  = styled_axes(gca,AX,TXT,GRID);
hold on; grid on;
for i = 1:length(alphas_cp)
    [xu, Cpu, xl, Cpl] = pressure_dist('2412', alphas_cp(i), 150);
    plot(xu, -Cpu, 'Color', cmap_cp(i,:), 'DisplayName', ['\alpha = ' num2str(alphas_cp(i)) '°']);
    plot(xl, -Cpl, 'Color', cmap_cp(i,:), 'LineStyle','--','HandleVisibility','off');
end
set(gca,'YDir','reverse');
xlabel('x/c'); ylabel('–Cp');
title('NACA 2412 — Surface Pressure Distribution','Color',TXT,'FontWeight','bold');
legend('show','TextColor',TXT,'EdgeColor',GRID,'Color',AX);
saveFig(fig3, '../results/matlab_03_pressure.png');

%% ── 4. Reynolds Sensitivity ──────────────────────────────────
Re_vals = logspace(5, 7, 50);
LD_re   = arrayfun(@(Re) aero_coeff_ld('2412', 6.0, Re), Re_vals);
fig4 = styled_figure(BG);
styled_axes(gca,AX,TXT,GRID);
semilogx(Re_vals, LD_re, 'Color', colors(1,:));
hold on;
area(Re_vals, LD_re,'FaceColor',colors(1,:),'FaceAlpha',0.15,'EdgeColor','none');
grid on;
xlabel('Reynolds Number'); ylabel('L/D Ratio');
title('NACA 2412 — Reynolds Number Sensitivity  |  α = 6°','Color',TXT,'FontWeight','bold');
saveFig(fig4, '../results/matlab_04_reynolds.png');

%% ── 5. Performance Summary Table ─────────────────────────────
fprintf('\n════════════════════════════════════════════════\n');
fprintf('  Performance Summary  (α = 6°, Re = 3×10⁶)\n');
fprintf('════════════════════════════════════════════════\n');
fprintf('%-12s %8s %10s %10s\n','Airfoil','Cl','Cd','L/D');
fprintf('%s\n', repmat('─',1,44));
for k = 1:length(airfoils)
    [Cl, Cd] = aero_coeff(airfoils{k}, 6.0, 3e6);
    fprintf('NACA %-7s %8.4f %10.5f %10.2f\n', airfoils{k}, Cl, Cd, Cl/Cd);
end
fprintf('\n✅  All MATLAB figures saved to ../results/\n\n');

%% ════════════════════════════════════════════════════════════
%  LOCAL FUNCTIONS
%% ════════════════════════════════════════════════════════════

function [xu, yu, xl, yl] = naca4_geom(naca, n)
    m = str2double(naca(1))/100;
    p = str2double(naca(2))/10;
    t = str2double(naca(3:4))/100;
    beta = linspace(0, pi, n);
    x    = 0.5*(1-cos(beta));
    yt   = (t/0.2)*(0.2969*sqrt(x) - 0.1260*x - 0.3516*x.^2 + 0.2843*x.^3 - 0.1015*x.^4);
    yc   = zeros(size(x));
    dyc  = zeros(size(x));
    idx  = x < p;
    if p > 0
        yc(idx)  = m/p^2*(2*p*x(idx)-x(idx).^2);
        yc(~idx) = m/(1-p)^2*((1-2*p)+2*p*x(~idx)-x(~idx).^2);
        dyc(idx)  = 2*m/p^2*(p-x(idx));
        dyc(~idx) = 2*m/(1-p)^2*(p-x(~idx));
    end
    theta = atan(dyc);
    xu = x - yt.*sin(theta);  yu = yc + yt.*cos(theta);
    xl = x + yt.*sin(theta);  yl = yc - yt.*cos(theta);
end

function [Cl, Cd] = aero_coeff(naca, alpha_deg, Re)
    m = str2double(naca(1))/100;
    p = str2double(naca(2))/10;
    t = str2double(naca(3:4))/100;
    alpha    = deg2rad(alpha_deg);
    alpha_L0 = -deg2rad(2*m);
    Cl       = 2*pi*(alpha - alpha_L0);
    alpha_s  = deg2rad(15 + 4*m);
    if abs(alpha) > alpha_s
        Cl = Cl * exp(-8*(abs(alpha)-alpha_s));
    end
    Cd = 0.074/Re^0.2 + 0.006*t + Cl^2/(pi*8);
end

function ld = aero_coeff_ld(naca, alpha_deg, Re)
    [Cl, Cd] = aero_coeff(naca, alpha_deg, Re);
    ld = Cl / max(Cd, 1e-10);
end

function [xu, Cpu, xl, Cpl] = pressure_dist(naca, alpha_deg, n)
    [xu, yu, xl, yl] = naca4_geom(naca, n);
    alpha = deg2rad(alpha_deg);
    dyu   = gradient(yu, xu);
    dyl   = gradient(yl, xl);
    Cpu   = -2*(alpha + dyu);  Cpu = max(min(Cpu,1),-6);
    Cpl   = -2*(alpha - dyl);  Cpl = max(min(Cpl,1),-6);
    le = 5;
    Cpu(1:le) = Cpu(1:le) - 0.8*abs(alpha)*linspace(1,0,le)';
end

function fig = styled_figure(bg)
    fig = figure('Color', bg, 'Units','normalized','Position',[0.1 0.1 0.8 0.6]);
end

function ax = styled_axes(ax, axbg, txt, gridcol)
    set(ax,'Color',axbg,'XColor',txt,'YColor',txt,...
        'GridColor',gridcol,'GridAlpha',0.6,'GridLineStyle','--',...
        'FontName','Consolas','FontSize',10);
end

function saveFig(fig, path)
    exportgraphics(fig, path, 'Resolution', 150);
    fprintf('  ✓  Saved %s\n', path);
end
