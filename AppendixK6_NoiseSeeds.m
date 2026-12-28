function AppendixK6_NoiseSeeds()
%% ============================================================
%  AppendixK6_NoiseSeeds.m       (Appendix K of the thesis, Table 5.5)
%  Does the result of AppendixD_SelfSensing.m depend on the particular
%  sensor-noise sequence that was used?
%
%  The realistic self-sensing run of Section 5.4 is repeated for N = 50 noise
%  seeds (1 to 50). Every model parameter stays fixed; only the noise changes.
%  Seed 1 is the run of Appendix D. The 50 wires are simulated side by side
%  as row vectors, each with its own noise sequence.
%
%  Results : Table 5.5 (mean, standard deviation, minimum, maximum, seed 1).
%  Run     : type AppendixK6_NoiseSeeds in MATLAB R2018a or later.
%            Nothing is saved to disk.
% ============================================================

%% 1) True wires and controller model (Table 4.1, Section 4.8)
n = 50;                                             % number of noise seeds
d = 150e-6; Lw = 10e-3; Ac = pi*(d/2)^2;            % diameter (m), length (m), section (m^2)
P = struct('m',6450*Ac*Lw,'cp',837,'L',24000,'As',68,'Af',78,'aA',pi/10,'Tamb',25,'Tset',90, ...
    'rate',6.5,'Ilimit',0.4,'S',pi*d*Lw,'RA',1.00e-6*Lw/Ac,'RM',0.80e-6*Lw/Ac,'h',120,'e',0.30);
E = P; E.h = 110; E.e = 0.35;                       % loss parameters assumed by the controller

%% 2) Sensor noise and estimator settings (Equation 4.14)
dt = 0.005; N = round(45/dt);                       % loop period (s), number of periods
alpha = dt/(0.05+dt);                               % 50 ms low-pass filter
noise = zeros(N,n);
for s = 1:n, rng(s,'twister'); noise(:,s) = 0.002*randn(N,1); end      % noise of 2 mOhm

%% 3) Closed loop on the estimated state, one column per seed
T = P.Tamb*ones(N+1,n); Th = T;                     % true and estimated temperature (degC)
x = ones(N+1,n); xh = x;                            % true and estimated martensite fraction
I = zeros(N+1,n); obs = false(N+1,n);               % current (A), observable samples
for k = 1:N
    I(k,:) = Iff_cmd(Th(k,:),xh(k,:),E);                                       % controller
    [T(k+1,:),x(k+1,:)] = rk4_step(T(k,:),x(k,:),I(k,:),dt,P);                 % true wires
    xi_raw = min(max((Rwire(x(k+1,:),P) + noise(k,:) - E.RA)/(E.RM-E.RA),0),1);
    xh(k+1,:) = xh(k,:) + alpha*(xi_raw - xh(k,:));                            % filtered xi
    Tp = rk4_step(Th(k,:),xh(k,:),I(k,:),dt,E);                                % prediction of T
    b = xh(k+1,:) > 0.03 & xh(k+1,:) < 0.97;                                   % xi observable
    T_meas = P.As + acos(min(max(2*xh(k+1,:)-1,-1),1))/P.aA;                   % T from xi
    Th(k+1,:) = Tp + 0.5*b.*(T_meas - Tp);                                     % correction
    obs(k+1,:) = b;
end

%% 4) Metrics of every seed
M = zeros(n,7);
for s = 1:n
    i = find(T(:,s) >= P.Af,1,'first');             % first sample at or above A_f
    err = T(:,s) - Th(:,s);                         % estimation error (degC)
    M(s,:) = [(i-1)*dt, 1e3*dt*trapz(I(1:i,s).^2.*Rwire(x(1:i,s),P)), max(I(1:i,s)), ...
        rms_of(err), rms_of(err(obs(:,s))), rms_of(err(~obs(:,s))), P.Tset - T(end,s)];
end

%% 5) Table 5.5
name = {'Time to A_f (s)','Electrical energy (mJ)','Peak current (A)','RMS error, all time (C)', ...
    'RMS error, observable (C)','RMS error, dead-reckoning (C)','Offset T_set - T_ss (C)'};
fprintf('%-30s %10s %10s %10s %10s %10s\n',sprintf('Metric (N = %d seeds)',n),'mean','std','min','max','seed 1');
for j = 1:7
    v = M(:,j);
    fprintf('%-30s %10.4f %10.4f %10.4f %10.4f %10.4f\n', name{j}, mean(v), std(v), min(v), max(v), v(1));
end
end

function v = rms_of(e)
% Root mean square value
v = sqrt(mean(e.^2));
end

function R = Rwire(xi,p)
% Resistance from the martensite fraction, Equation (2.8) (ohm)
R = p.RA + (p.RM-p.RA)*xi;
end

function s = dxidT(T,p)
% Liang-Rogers heating branch, zero outside A_s..A_f
s = -0.5*p.aA*sin(p.aA*(T-p.As)).*(T > p.As & T < p.Af);
end

function Q = heat_loss(T,p)
% Convective and radiative losses to the ambient (W)
Q = p.S*(p.h*(T-p.Tamb) + p.e*5.670374419e-8*((T+273.15).^4 - (p.Tamb+273.15)^4));
end

function [dT,dx] = wire_ode(T,x,I,p)
% Energy balance of the wires
s = dxidT(T,p);
dT = (I.^2.*Rwire(x,p) - heat_loss(T,p))./(p.m*(p.cp - p.L*s));
dx = s.*dT;
end

function [T,x] = rk4_step(T,x,I,dt,p)
% One fourth-order Runge-Kutta step with the current held constant
[a,A] = wire_ode(T,x,I,p);
[b,B] = wire_ode(T+dt/2*a,x+dt/2*A,I,p);
[c,C] = wire_ode(T+dt/2*b,x+dt/2*B,I,p);
[d,D] = wire_ode(T+dt*c,x+dt*C,I,p);
T = T + dt/6*(a+2*b+2*c+d);
x = min(max(x + dt/6*(A+2*B+2*C+D),0),1);
end

function I = Iff_cmd(T,x,p)
% Feed-forward law, Equation (2.9); hold once T_set is reached
C = p.m*(p.cp - p.L*dxidT(T,p));
I = min(sqrt(max(0,C*p.rate.*(T < p.Tset) + heat_loss(T,p))./Rwire(x,p)), p.Ilimit);
end
