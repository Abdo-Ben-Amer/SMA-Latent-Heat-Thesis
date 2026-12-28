function AppendixK5_DatasheetClamp()
%% ============================================================
%  AppendixK5_DatasheetClamp.m   (Appendix K of the thesis)
%  Two independent checks of the lumped (0-D) model:
%
%  A) DATASHEET (Section 4.9.1). The Flexinol datasheet gives about 1 s of
%     heating at 410 mA and 2.0 s of cooling for this wire. The pure wire is
%     heated at 0.41 A and cooled from 90 degC, for three convection
%     coefficients h and three stress shifts of the transformation window.
%
%  B) CLAMPS (Section 6.8). The wire is resolved along its length, with both
%     ends held at the ambient temperature by the clamps:
%       rho*Ceff*dT/dt = lambda*d2T/dx2 + I^2*rho_e/A^2 - q(T)
%     Half of the wire is solved (symmetry). The current is computed from the
%     0-D law at the center of the wire. L = 0 means the 0-D model itself.
%     Drives: LHC = FF-LHC, FF = without latent term, M1 = Method 1.
%
%  Run : type AppendixK5_DatasheetClamp in MATLAB R2018a or later. It takes
%        a few minutes; nothing is saved to disk.
% ============================================================

%% A) Datasheet check
fprintf('A. h | shift | t to A_f at 0.41 A | cooling 90 C -> M_f | cooling to xi = 0.875 (last 0.5%% of 4%% strain excluded)\n');
for h = [120 153 250]
    for shift = [0 10 20]
        o = heat(0,'CC',h,18,shift,8);
        [t_Mf,t_875] = cool(h,shift);
        fprintf('%4d | %2d | %6.3f | %6.3f | %6.3f\n', h, shift, o.t, t_Mf, t_875);
    end
end

%% B) End conduction, for two values of the thermal conductivity lambda (W/m.K)
fprintf('\nB. L (mm) | lambda | drive | t_As | t_Af (center) | E (mJ) to A_f | austenite %% at A_f | center at 25 s | austenite %% at 25 s\n');
for lam = [18 8.6]
    for L = [0 10 20 50 100]*1e-3
        if L == 0 && lam ~= 18, continue; end          % the 0-D model does not depend on lambda
        for drive = {'LHC','FF','M1'}
            o = heat(L,drive{1},120,lam,0,25);
            fprintf('%4g | %4.1f | %-3s | %6.3f | %6.3f | %8.1f | %5.1f | %6.2f | %5.1f\n', ...
                L*1e3, lam, drive{1}, o.tAs, o.t, o.E, o.aust, o.Tc, o.austEnd);
        end
    end
end
end

function o = heat(L,drive,h,lam,shift,tmax)
% Heating run. L = wire length between the clamps (m), 0 = lumped model;
% shift = stress shift of A_s and A_f (degC); tmax = simulated time (s).
d = 150e-6; A = pi*d^2/4; rc = 6450; cp = 837; Lat = 24000; Ta = 25;      % wire data (Table 4.1)
As = 68+shift; Af = As+10; Ts = Af+12; aA = pi/10;                        % window and target (degC)
if L > 0                                                                  % grid from clamp (1) to center (n)
    n = max(41,round(L/2/1.25e-4)+1); dx = (L/2)/(n-1); dt = 5e-4; Lt = L;
else
    n = 1; dx = 1; dt = 1e-3; Lt = 0.01;
end
w = ones(n,1); if n > 1, w([1 n]) = 0.5; end                              % trapezoidal weights
phi = 0.15*strcmp(drive,'M1');                                            % filler only in Method 1
Iset = sqrt(q(Ts)*A^2/1e-6);                                              % holding current of Method 1 (A)
T = Ta*ones(n,1); energy = 0;
o = struct('tAs',NaN,'t',NaN,'E',NaN,'aust',NaN);
for k = 1:round(tmax/dt)                                                  % midpoint (second-order) time steps
    t = (k-1)*dt;
    [r,P] = rhs(t,T);
    T = T + dt*rhs(t+dt/2,T+dt/2*r);
    energy = energy + P*dt;
    if isnan(o.tAs) && T(n) >= As, o.tAs = k*dt; end
    if isnan(o.t) && T(n) >= Af, o.t = k*dt; o.E = 1e3*energy; o.aust = austenite(T); end
end
o.Tc = T(n); o.austEnd = austenite(T);
    function v = austenite(T)       % transformed part of the wire length (%)
        v = 100*(1 - sum(w.*xi(T))/sum(w));
    end
    function v = xi(T)              % martensite fraction on the heating branch
        v = 0.5*(cos(aA*(min(max(T,As),Af)-As))+1);
    end
    function v = slope(T)           % dxi/dT on the heating branch
        v = -0.5*aA*sin(aA*(T-As)).*(T > As & T < Af);
    end
    function v = q(T)               % surface losses per unit volume (W/m^3)
        v = 4/d*(h*(T-Ta) + 0.3*5.670374419e-8*((T+273.15).^4-(Ta+273.15)^4));
    end
    function I = current(t,Tc)      % drive current from the center temperature (A)
        switch drive
            case 'CC', I = 0.41;
            case 'M1', I = Iset*min(t/10,1);
            otherwise               % feed-forward with (LHC) or without (FF) latent term
                C = cp - strcmp(drive,'LHC')*Lat*slope(Tc);
                I = min(0.4,sqrt(max(0,rc*C*(Ts-Ta)/10*(Tc < Ts) + q(Tc))*A^2/((1-0.2*xi(Tc))*1e-6)));
        end
    end
    function [r,P] = rhs(t,T)       % heating rate of every node (degC/s) and total power (W)
        I = current(t,T(n));
        rho_e = (1-0.2*xi(T))*1e-6;                                       % local resistivity (ohm.m)
        src = I^2*rho_e/A^2 - q(T);
        if n > 1                                                          % axial conduction, symmetric center
            src(2:n-1) = src(2:n-1) + lam*(T(3:n)-2*T(2:n-1)+T(1:n-2))/dx^2;
            src(n) = src(n) + lam*2*(T(n-1)-T(n))/dx^2;
        end
        r = src./((1-phi)*rc*(cp - Lat*slope(T)) + phi*2260*710);
        if n > 1, r(1) = 0; end                                           % clamp stays at the ambient temperature
        P = I^2*(sum(w.*rho_e)/sum(w))*Lt/A;
    end
end

function [t_Mf,t_875] = cool(h,shift)
% Natural cooling of the lumped wire from 90 degC + shift: time to M_f and to xi = 0.875
Ms = 52+shift; Mf = 42+shift; aM = pi/10; dt = 5e-4;
T_875 = Mf + acos(2*0.875-1)/aM;                                          % temperature at xi = 0.875
T = 90+shift; t = 0; t_875 = NaN;
while T > Mf
    T = T + dt*rate(T+dt/2*rate(T)); t = t + dt;
    if isnan(t_875) && T <= T_875, t_875 = t; end
end
t_Mf = t;
    function v = rate(T)            % cooling rate (degC/s)
        s = -0.5*aM*sin(aM*(T-Mf))*(T > Mf && T < Ms);
        v = -4/150e-6*(h*(T-25) + 0.3*5.670374419e-8*((T+273.15)^4-298.15^4))/(6450*(837-24000*s));
    end
end
