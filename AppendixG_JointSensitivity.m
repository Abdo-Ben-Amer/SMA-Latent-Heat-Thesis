function AppendixG_JointSensitivity()
%% ============================================================
%  AppendixG_JointSensitivity.m  (Appendix G of the thesis)
%  Joint sensitivity of the speedup of Method 2 (FF-LHC) over Method 1
%  (composite) when five parameters change AT THE SAME TIME:
%    h (convection), L (latent heat), A_f - A_s (window width),
%    phi (filler fraction) and a common scale of the resistivities.
%
%    Part A: full factorial, all 3x3x3x4x3 = 324 combinations.
%    Part B: Monte Carlo, 800 random draws from uniform distributions.
%
%  A case is valid when the solver covers the whole 45 s window and both
%  methods reach A_f inside it.
%
%  Solver tolerances are looser than in Appendix F (1e-6 instead of 1e-8,
%  largest step 0.1 s) because 1124 cases are solved; the current ceiling
%  is 0.7 A, as in Appendix F.
%
%  Results : Figure G.1 and Tables G.1 and G.2.
%  Run     : type AppendixG_JointSensitivity in MATLAB R2018a or later. It
%            takes several minutes. The figure is only displayed; nothing is
%            saved to disk.
% ============================================================

%% 1) Baseline: h, L, window width, phi, resistivity scale
base = run_case([120 24000 10 0.15 1.0]);

%% 2) Part A: full factorial (the resistivity scale changes fastest)
[r,phi,w,L,h] = ndgrid([0.8 1.0 1.2],[0.05 0.10 0.15 0.20],[8 10 12],[18000 24000 30000],[80 120 160]);
combos = [h(:) L(:) w(:) phi(:) r(:)];
fprintf('Full factorial: %d combinations\n', size(combos,1));
[speed_ff,combos] = run_all(combos, 'FULL FACTORIAL');
name = {'Worst','Best'};
[~,i_worst] = min(speed_ff);  [~,i_best] = max(speed_ff);
i_ext = [i_worst i_best];
for k = 1:2
    fprintf('%s case for Method 2: speedup=%.1f%% at h=%g, L=%g, window=%g, phi=%g, res_scale=%g\n', ...
        name{k}, speed_ff(i_ext(k)), combos(i_ext(k),:));
end

%% 3) Part B: Monte Carlo, uniform draws inside the ranges of Appendix F
rng(42,'twister');                          % fixed seed, reproducible draws
N    = 800;
low  = [80  18000  8 0.05 0.8];
high = [160 30000 12 0.20 1.2];
draws = repmat(low,N,1) + repmat(high-low,N,1).*rand(N,5);
speed_mc = run_all(draws, 'MONTE CARLO');

%% 4) Figure G.1: distribution of the speedup in both parts
figure('Color','w','Position',[100 100 1400 640]);
histogram_panel(1, speed_mc, [0.29 0.47 0.76], sprintf('Monte Carlo (N=%d, joint random draws)',N), base(1));
ylabel('Count','FontSize',12);
histogram_panel(2, speed_ff, [0.80 0.44 0.18], sprintf('Full factorial (%d joint combinations)',size(combos,1)), base(1));
end

function [speed,cases] = run_all(cases,name)
% Solve every row of cases, drop invalid rows and print the statistics (Table G.1)
n = size(cases,1);
out = zeros(n,2);                           % speedup (%), energy saving (%)
for k = 1:n, out(k,:) = run_case(cases(k,:)); end
valid = ~isnan(out(:,1));
cases = cases(valid,:); speed = out(valid,1); energy = out(valid,2);
fprintf('\n=== %s RESULTS: %d/%d valid cases ===\n', name, sum(valid), n);
fprintf('Speedup: mean=%.1f%%  median=%.1f%%  std=%.1f%%  min=%.1f%%  max=%.1f%%\n', mean(speed), median(speed), std(speed), min(speed), max(speed));
fprintf('5th / 95th percentile speedup: %.1f%% / %.1f%%\n', pctile(speed,5), pctile(speed,95));
fprintf('Cases where Method 2 does NOT beat Method 1 (speedup <= 0): %d\n', sum(speed <= 0));
fprintf('Energy saving: mean=%.1f%%  std=%.1f%%  min=%.1f%%  max=%.1f%%\n', mean(energy), std(energy), min(energy), max(energy));
end

function out = run_case(c)
% Speedup and energy saving of Method 2 over Method 1 for one parameter set,
% c = [h, L, window width, phi, resistivity scale]. NaN when the case is invalid.
d = 150e-6; Lwire = 10e-3; cp = 837; Tamb = 25; As = 68; theat = 10;    % fixed wire and drive data
Ac = pi*(d/2)^2; Asurf = pi*d*Lwire; m = 6450*Ac*Lwire;                 % geometry and mass of the pure wire
Af = As + c(3); aA = pi/c(3); Tset = Af + 12;                           % window, target temperature
m_SMA = (1-c(4))*m; C_filler = c(4)*2260*Ac*Lwire*710;                  % composite: active mass, filler (J/K)
slope = @(T) (T > As && T < Af)*(-0.5*aA*sin(aA*(T-As)));               % dxi/dT, heating branch
loss  = @(T) c(1)*Asurf*(T-Tamb) + 0.3*5.670374419e-8*Asurf*((T+273.15)^4-(Tamb+273.15)^4);
Rw    = @(xi) c(5)*(1.00e-6 - 0.20e-6*xi)*Lwire/Ac;                     % resistance (ohm)
Cpure = @(T) m*cp - m*c(2)*slope(T);                                    % pure wire (J/K)
Ccomp = @(T) m_SMA*cp - m_SMA*c(2)*slope(T) + C_filler;                 % composite (J/K)
Iset  = sqrt(loss(Tset)/Rw(0));                                         % holding current (A)
Iramp = @(t,x) Iset*min(t/theat,1);                                     % Method 1
Iff   = @(t,x) min(sqrt(max(0,Cpure(x(1))*(Tset-Tamb)/theat*(x(1) < Tset) + loss(x(1)))/Rw(x(2))),0.7);   % Method 2
[t1,E1] = heat_wire(Iramp,Ccomp);
[t2,E2] = heat_wire(Iff,Cpure);
out = 100*[t1-t2, E1-E2]./[t1, E1];
    function [t_Af,E] = heat_wire(Icmd,Ceff)
        % Heat the wire with the current law Icmd(t,x); time and energy up to A_f
        rhs = @(t,x) [1; slope(x(1))]*(Icmd(t,x)^2*Rw(x(2)) - loss(x(1)))/Ceff(x(1));
        [t,x] = ode45(rhs,[0 45],[Tamb;1],odeset('RelTol',1e-6,'AbsTol',1e-6,'MaxStep',0.1));
        i = find(x(:,1) >= Af,1,'first');
        if t(end) < 45 || isempty(i), t_Af = NaN; E = NaN; return; end
        P = arrayfun(@(k) Icmd(t(k),x(k,:))^2*Rw(x(k,2)),(1:i)');
        t_Af = t(i); E = trapz(t(1:i),P);
    end
end

function y = pctile(x,q)
% Percentile q of x with linear interpolation (no toolbox needed)
xs = sort(x(:));
y = interp1(1:numel(xs),xs,(q/100)*(numel(xs)-1)+1);
end

function histogram_panel(s,x,color,name,base_speed)
% Panel s of Figure G.1: 30 bins and a dashed line at the thesis baseline
ax = axes('Position',[0.06+(s-1)*0.495 0.12 0.425 0.74]);
edges = linspace(min(x),max(x),31);
cnt = histc(x,edges);
cnt(end-1) = cnt(end-1) + cnt(end);         % the maximum belongs to the last bin
bar((edges(1:end-1)+edges(2:end))/2,cnt(1:end-1),1,'FaceColor',color,'EdgeColor','w'); hold on;
yl = [0 1.15*max(cnt(1:end-1))];
plot([0 0],yl,'k-','LineWidth',1);
hb = plot([base_speed base_speed],yl,'--','Color',[0.86 0.08 0.24],'LineWidth',2);
xlim([-5 85]); ylim(yl);
set(ax,'XTick',0:10:80,'FontSize',11,'Box','on');
title(name,'FontSize',13,'FontWeight','normal');
xlabel('Method-2 heating speedup vs Method-1 (%)','FontSize',11);
legend(hb,sprintf('Thesis baseline (%.1f%%)',base_speed),'Location','northwest');
end
