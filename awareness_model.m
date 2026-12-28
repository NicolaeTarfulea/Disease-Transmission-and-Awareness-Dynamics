% awareness_model MATLAB code for the paper
% "When Information Goes Viral: Linking Disease Transmission and
% Awareness Dynamics".
%
%   Running this script reproduces every numerical result of the paper:
%     Section 1  RK4 convergence test            -> Table 1, Figure 1
%     Section 2  Eigenvalues at the DFE          -> check of Theorem 6
%     Section 3  Scenario 1, several gamma       -> Table 3, Figures 2-3
%     Section 4  Scenario 1, gamma sweep         -> Figure 4
%     Section 5  Scenario 2, (gamma,delta) map   -> Figure 5
%     Section 6  Scenario 3, endemic equilibria  -> Figure 6
%   Each section can also be run on its own (Ctrl+Enter), after the
%   script has been run once.
%
%   Model state:  x = [I_a; I_u; S_a; S_u; R_a; R_u]

clear; close all; clc;

%% ===================== Section 1: RK4 convergence ======================
p  = awareness_params();
x0 = [0; 0.01; 0; 0.99; 0; 0];   % 1% unaware infected, rest unaware susceptible
T  = 60;
[~, Xref] = rk4(@awareness_rhs, [0 T], x0, 1e-3, p);  xref = Xref(end,:);
hs  = [1 0.5 0.25 0.125 0.0625];  err = zeros(size(hs));
for k = 1:numel(hs)
    [~, X] = rk4(@awareness_rhs, [0 T], x0, hs(k), p);
    err(k) = norm(X(end,:) - xref, inf);
end
order = log2(err(1:end-1)./err(2:end));
fprintf('==== Section 1: RK4 convergence (error at t = %g) ====\n', T);
disp(table(hs', err', [NaN order]', 'VariableNames', {'h','error','observed_order'}));
figure(1); clf;
loglog(hs, err, 'o-', hs, err(end)*(hs/hs(end)).^4, '--'); grid on
xlabel('h'); ylabel('max-norm error at t = 60'); legend('RK4','slope 4');
title('RK4 convergence');

%% ================ Section 2: eigenvalues at the DFE ====================
p  = awareness_params();  N0 = 1;
[Sa0, Su0] = awareness_dfe(p, N0);  E0 = [0; 0; Sa0; Su0; 0; 0];
[R0, Ra, Ru] = awareness_R0(p, Sa0, Su0);
D = p.alpha + p.eps + p.eps1;  kappa = p.eps - p.delta*Su0 + p.delta*Sa0 + p.gamma;
predicted = sort([D*(Ra-1), (D+p.gamma)*(Ru-1), -kappa, -p.eps, -(p.gamma+p.eps), 0]);
computed  = sort(real(eig(awareness_jacobian(E0, p)))).';
fprintf('\n==== Section 2: DFE stability ====\n');
fprintf('R0 = %.4f (R_a = %.4f, R_u = %.4f)\n', R0, Ra, Ru);
fprintf('first row: predicted eigenvalues (Theorem 6), second row: computed\n');
disp([predicted; computed]);

%% ========== Section 3: Scenario 1, several media rates gamma ===========
x0 = [0; 0.01; 0; 0.99; 0; 0];
T = 200;  h = 0.1;
gammas = [0 0.02 0.05 0.10 0.20];
cols = [0.52 0.73 0.95; 0.32 0.61 0.93; 0.15 0.49 0.88; 0.11 0.39 0.75; 0.05 0.24 0.49];
% gamma = 0 means no information sharing at all: with no media and no aware
% individuals at t = 0 nobody ever becomes aware, whatever delta is.
fprintf('\n==== Section 3: Scenario 1 (T = %g days) ====\n', T);
fprintf('%8s %8s %8s %8s %8s %9s %9s\n','gamma','R0(DFE)','R_init','peak I','t_peak','attack','deaths');
figure(2); clf;
subplot(1,2,1); hold on
subplot(1,2,2); hold on
for j = 1:numel(gammas)
    p = awareness_params('gamma', gammas(j));
    [t, X] = rk4(@awareness_rhs, [0 T], x0, h, p);
    o = awareness_outputs(t, X, p);
    if gammas(j) > 0
        [Sa0, Su0] = awareness_dfe(p, 1);  R0 = awareness_R0(p, Sa0, Su0);
    else
        R0 = NaN;   % gamma = 0: two families of DFEs, see the paper
    end
    fprintf('%8.2f %8.3f %8.3f %8.4f %8.1f %9.4f %9.5f\n', gammas(j), ...
        R0, awareness_R0(p,0,0.99), o.peak, o.tpeak, o.cuminc, o.deaths);
    subplot(1,2,1); plot(t, o.I, 'Color', cols(j,:), 'LineWidth', 1.5);
    subplot(1,2,2); plot(t, o.aware, 'Color', cols(j,:), 'LineWidth', 1.5);
end
subplot(1,2,1); xlabel('t (days)'); ylabel('I_a+I_u'); title('Total infected');
legend([{'\gamma = 0 (no information)'}, ...
        arrayfun(@(g) sprintf('\\gamma = %.2f',g), gammas(2:end), 'UniformOutput', false)]);
subplot(1,2,2); xlabel('t (days)'); ylabel('(S_a+I_a+R_a)/N'); title('Aware fraction'); ylim([0 1]);

% all six compartments for the baseline gamma = 0.05
p = awareness_params();
[t, X] = rk4(@awareness_rhs, [0 T], x0, h, p);
fprintf('state at t = %g: [%s], N = %.4f\n', T, num2str(X(end,:),'%.4g '), sum(X(end,:)));
figure(3); clf;
plot(t, X, 'LineWidth', 1.5);
legend('I_a','I_u','S_a','S_u','R_a','R_u'); xlabel('t (days)'); ylabel('fraction of N(0)');
title('Compartments, baseline parameters (\gamma = 0.05)');

%% ============== Section 4: Scenario 1, sweep over gamma ================
x0 = [0; 0.01; 0; 0.99; 0; 0];  T = 365;  h = 0.1;
gs = linspace(0, 0.3, 61);
peak = zeros(size(gs)); attack = peak; deaths = peak; R0v = peak; Rinit = peak;
for j = 1:numel(gs)
    p = awareness_params('gamma', gs(j));
    [t, X] = rk4(@awareness_rhs, [0 T], x0, h, p);
    o = awareness_outputs(t, X, p);
    peak(j) = o.peak; attack(j) = o.cuminc; deaths(j) = o.deaths;
    [Sa0, Su0] = awareness_dfe(p, 1);
    R0v(j) = awareness_R0(p, Sa0, Su0);  Rinit(j) = awareness_R0(p, 0, 0.99);
end
figure(4); clf;
subplot(2,2,1); plot(gs, peak, 'LineWidth', 1.5);   xlabel('\gamma'); title('Peak of I_a+I_u');
subplot(2,2,2); plot(gs, attack, 'LineWidth', 1.5); xlabel('\gamma'); title('Cumulative incidence (attack size)');
subplot(2,2,3); plot(gs, deaths, 'LineWidth', 1.5); xlabel('\gamma'); title('Disease-induced deaths');
subplot(2,2,4); plot(gs, Rinit, gs, R0v, '--', 'LineWidth', 1.5); yline(1, ':');
xlabel('\gamma'); legend('initial reproduction number','R_0 at the DFE'); title('Reproduction numbers');
fprintf('\n==== Section 4: gamma sweep (T = %g days) ====\n', T);
idx = [1 5 11 21 41 61];
disp(table(gs(idx)', peak(idx)', attack(idx)', deaths(idx)', R0v(idx)', Rinit(idx)', ...
     'VariableNames', {'gamma','peak','attack','deaths','R0_DFE','R_init'}));
fprintf('gamma=0: attack %.4f, gamma=0.3: attack %.4f (relative reduction %.1f%%)\n', ...
        attack(1), attack(end), 100*(1 - attack(end)/attack(1)));
p = awareness_params();
fprintf('lim_{gamma->inf} R0 = beta2*N0/D = %.4f\n', p.beta2/(p.alpha + p.eps + p.eps1));

%% ======== Section 5: Scenario 2, media vs person-to-person =============
x0 = [0; 0.01; 0; 0.99; 0; 0];  T = 365;  h = 0.2;
gg = 0:0.01:0.3;  dd = 0:0.01:0.3;
A = zeros(numel(dd), numel(gg));  P = A;
for i = 1:numel(dd)
    for j = 1:numel(gg)
        p = awareness_params('gamma', gg(j), 'delta', dd(i));
        [t, X] = rk4(@awareness_rhs, [0 T], x0, h, p);
        o = awareness_outputs(t, X, p);  A(i,j) = o.cuminc;  P(i,j) = o.peak;
    end
end
figure(5); clf;
subplot(1,2,1); imagesc(gg, dd, A); axis xy; colorbar;
xlabel('\gamma (media)'); ylabel('\delta (person-to-person)'); title('Attack size');
subplot(1,2,2); imagesc(gg, dd, P); axis xy; colorbar;
xlabel('\gamma (media)'); ylabel('\delta (person-to-person)'); title('Peak infected');
colormap(flipud(gray));
fprintf('\n==== Section 5: (gamma,delta) map ====\n');
fprintf('attack size: gamma=0 (any delta) %.4f | gamma=0.05,delta=0 %.4f | gamma=0.05,delta=0.1 %.4f | gamma=delta=0.3 %.4f\n', ...
        A(1,1), A(1,6), A(11,6), A(end,end));

%% ============ Section 6: Scenario 3, endemic equilibria ================
% mu > eps.  Interior E* (I_u > 0) when Phi(Lambda) < 0, aware-only E_a
% (I_u = 0) when Phi(Lambda) > 0.  Demographic rates are deliberately
% inflated so that the long-term behaviour is visible.
x0 = [0; 0.01; 0; 0.99; 0; 0];  T = 4000;  h = 0.5;
deltas = [0.01 0.02];
fprintf('\n==== Section 6: endemic equilibria (mu > eps) ====\n');
figure(6); clf;
for j = 1:2
    p = awareness_params('eps',0.01,'mu',0.012,'eps1',0.05,'gamma',0.01,'delta',deltas(j));
    [Estar, Ea, info] = awareness_endemic(p);
    fprintf('\ndelta = %.2f: theta = %.4f (< %.4f), Su* = %.4f, Lambda = %.4f, Phi(Lambda) = %.3e\n', ...
            deltas(j), info.theta, info.theta_max, info.Sustar, info.Lambda, info.PhiLambda);
    D = p.alpha + p.eps + p.eps1;
    for k = 1:size(Estar,1)
        fprintf('  E*  = [%s]\n  eig(J) = %s\n', num2str(Estar(k,:),'%.5f '), ...
                mat2str(eig(awareness_jacobian(Estar(k,:)',p)).',4));
    end
    for k = 1:size(Ea,1)
        fprintf('  E_a = [%s], transversal eigenvalue beta4*Su-(gamma+D) = %.4f\n', ...
                num2str(Ea(k,:),'%.5f '), p.beta4*Ea(k,4) - (p.gamma + D));
        fprintf('  eig(J) at E_a = %s\n', mat2str(eig(awareness_jacobian(Ea(k,:)',p)).',4));
    end
    [t, X] = rk4(@awareness_rhs, [0 T], x0, h, p);
    fprintf('  RK4 state at t = %g: [%s], prevalence I/N = %.4f\n', T, ...
            num2str(X(end,:),'%.5f '), (X(end,1)+X(end,2))/sum(X(end,:)));
    subplot(1,2,j);
    semilogy(t, X(:,1), t, max(X(:,2),1e-12), 'LineWidth', 1.5); hold on
    if ~isempty(Estar)
        yline(Estar(1,1),'--'); yline(Estar(1,2),'--');
    else
        yline(Ea(1,1),'--');
    end
    ylim([1e-8 1]); xlabel('t'); legend('I_a','I_u'); title(sprintf('\\delta = %.2f', deltas(j)));
end

%% ======================================================================
%%                           MATLAB FUNCTIONS
%% ======================================================================

function p = awareness_params(varargin)
%AWARENESS_PARAMS  Baseline parameters (time in days, populations as
%   fractions of N(0) = 1).  Name-value pairs override fields, e.g.
%   awareness_params('gamma',0.1,'delta',0.02).
p.beta1 = 0.25;          % S_a -- I_u
p.beta2 = 0.10;          % S_a -- I_a   (smallest: both aware)
p.beta3 = 0.30;          % S_u -- I_a
p.beta4 = 0.50;          % S_u -- I_u   (largest: both unaware)
p.alpha = 0.10;          % recovery rate
p.delta = 0.10;          % person-to-person information sharing rate
p.gamma = 0.05;          % mass-/social-media information rate
p.eps   = 1/(70*365);    % natural mortality rate
p.mu    = p.eps;         % birth rate (mu = eps: DFE regime)
p.eps1  = 0.005;         % disease-induced mortality rate
for k = 1:2:numel(varargin)
    p.(varargin{k}) = varargin{k+1};
end
end

function dx = awareness_rhs(~, x, p)
%AWARENESS_RHS  Right-hand side of the six-compartment model.
Ia = x(1); Iu = x(2); Sa = x(3); Su = x(4); Ra = x(5); Ru = x(6);
N  = sum(x);
A  = Ia + Sa + Ra;
D  = p.alpha + p.eps + p.eps1;
dx = [ p.beta1*Sa*Iu + p.beta2*Sa*Ia + p.beta3*Su*Ia + p.gamma*Iu - D*Ia;
       p.beta4*Su*Iu - (p.gamma + D)*Iu;
      -p.beta1*Sa*Iu - p.beta2*Sa*Ia + p.delta*A*Su + p.gamma*Su - p.eps*Sa;
      -p.beta3*Su*Ia - p.beta4*Su*Iu - p.delta*A*Su - p.gamma*Su - p.eps*Su + p.mu*N;
       p.alpha*Ia + p.gamma*Ru - p.eps*Ra;
       p.alpha*Iu - (p.gamma + p.eps)*Ru ];
end

function [t, X] = rk4(f, tspan, x0, h, p)
%RK4  Classical fourth-order Runge-Kutta method with fixed step size.
%   X has one row per time point (like ode45).
t0 = tspan(1);  T = tspan(2);
n  = ceil((T - t0)/h);   h = (T - t0)/n;
t  = t0 + h*(0:n)';
x  = x0(:);
X  = zeros(n+1, numel(x));  X(1,:) = x.';
for k = 1:n
    tk = t(k);
    k1 = f(tk,       x,          p);
    k2 = f(tk + h/2, x + h/2*k1, p);
    k3 = f(tk + h/2, x + h/2*k2, p);
    k4 = f(tk + h,   x + h*k3,   p);
    x  = x + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
    X(k+1,:) = x.';
end
end

function [Sa0, Su0] = awareness_dfe(p, N0)
%AWARENESS_DFE  Disease-free equilibrium (mu = eps) with total population N0.
if abs(p.mu - p.eps) > 1e-14*max(1,p.eps)
    warning('awareness_dfe: a nontrivial DFE exists only when mu = eps.');
end
b = p.eps + p.gamma + p.delta*N0;
Su0 = 2*p.eps*N0/(b + sqrt(b^2 - 4*p.delta*p.eps*N0));  % smaller root, stable form
Sa0 = N0 - Su0;
end

function [R0, Ra, Ru] = awareness_R0(p, Sa, Su)
%AWARENESS_R0  Spectral radius of F*V^{-1} at susceptible levels (Sa,Su):
%   R_0 at the DFE, or the initial reproduction number at the initial state.
D  = p.alpha + p.eps + p.eps1;
Ra = (p.beta2*Sa + p.beta3*Su)/D;
Ru = p.beta4*Su/(D + p.gamma);
R0 = max(Ra, Ru);
end

function J = awareness_jacobian(x, p)
%AWARENESS_JACOBIAN  Analytic Jacobian of awareness_rhs at state x.
Ia = x(1); Iu = x(2); Sa = x(3); Su = x(4); Ra = x(5);
A = Ia + Sa + Ra;  D = p.alpha + p.eps + p.eps1;
b1 = p.beta1; b2 = p.beta2; b3 = p.beta3; b4 = p.beta4;
de = p.delta; ga = p.gamma; ep = p.eps; mu = p.mu; al = p.alpha;
J = [ b2*Sa+b3*Su-D,   b1*Sa+ga,     b1*Iu+b2*Ia,          b3*Ia,                     0,          0;
      0,               b4*Su-ga-D,   0,                    b4*Iu,                     0,          0;
     -b2*Sa+de*Su,    -b1*Sa,       -b1*Iu-b2*Ia+de*Su-ep,  de*A+ga,                  de*Su,      0;
     -b3*Su-de*Su+mu, -b4*Su+mu,    -de*Su+mu,            -b3*Ia-b4*Iu-de*A-ga-ep+mu, -de*Su+mu,  mu;
      al,              0,            0,                    0,                        -ep,         ga;
      0,               al,           0,                    0,                         0,         -(ga+ep)];
end

function out = awareness_outputs(t, X, p)
%AWARENESS_OUTPUTS  Peak, attack size, deaths and aware fraction of a trajectory.
Ia = X(:,1); Iu = X(:,2); Sa = X(:,3); Su = X(:,4);
I  = Ia + Iu;
inc = p.beta1*Sa.*Iu + p.beta2*Sa.*Ia + p.beta3*Su.*Ia + p.beta4*Su.*Iu;
out.I        = I;
out.N        = sum(X, 2);
out.aware    = (X(:,1) + X(:,3) + X(:,5))./out.N;
[out.peak, k] = max(I);   out.tpeak = t(k);
out.cuminc   = trapz(t, inc);          % attack size (cumulative incidence)
out.deaths   = trapz(t, p.eps1*I);     % disease-induced deaths
end

function [Estar, Ea, info] = awareness_endemic(p)
%AWARENESS_ENDEMIC  Endemic equilibria (requires mu > eps), Lemma 8.
%   Estar: interior equilibria (I_u > 0), zeros of Phi on (0, Lambda).
%   Ea   : aware-only equilibria (I_u = 0), zeros of psi on (0, D/beta3).
%   Each equilibrium is a row [I_a I_u S_a S_u R_a R_u].
D  = p.alpha + p.eps + p.eps1;  th = p.mu - p.eps;
info.theta = th;  info.theta_max = p.eps*p.eps1/(p.eps + p.alpha);
info.Sustar = NaN; info.Lambda = NaN; info.Phi0 = NaN; info.PhiLambda = NaN;
Estar = zeros(0,6);  Ea = zeros(0,6);
if ~(th > 0 && th < info.theta_max)
    info.message = 'No endemic equilibrium: need 0 < mu-eps < eps*eps1/(eps+alpha).';
    return
end
c   = th*p.eps/(p.eps*p.eps1 - th*(p.eps + p.alpha));  info.c = c;  % I* = c*(S_a*+S_u*)
Sus = (p.gamma + D)/p.beta4;  Lam = (D - p.beta3*Sus)/p.beta2;
info.Sustar = Sus;  info.Lambda = Lam;
if Lam > 0
    Phi = @(s) endemic_phi(s, p, c, Sus, D);
    info.Phi0 = Phi(0);  info.PhiLambda = Phi(Lam);
    Estar = scan_roots(Phi, 0, Lam, @(s) endemic_interior_state(s, p, c, Sus, D));
end
psi = @(sg) endemic_psi(sg, p, c, D);
Ea  = scan_roots(psi, 0, D/p.beta3, @(sg) endemic_aware_state(sg, p, c, D));
end

function [Ia, Iu, Ra, Ru] = endemic_comps(s, p, c, Sus, D)
I  = c*(s + Sus);
pa = (p.beta1*s + p.gamma)/(D + p.gamma - p.beta3*Sus + (p.beta1 - p.beta2)*s); % aware fraction of I
Ia = pa*I;  Iu = (1 - pa)*I;
Ru = p.alpha*Iu/(p.gamma + p.eps);  Ra = (p.alpha*Ia + p.gamma*Ru)/p.eps;
end

function v = endemic_phi(s, p, c, Sus, D)
[Ia, Iu, Ra] = endemic_comps(s, p, c, Sus, D);
v = p.delta*Sus*(s + Ia + Ra) + p.gamma*Sus - p.eps*s - s*(p.beta1*Iu + p.beta2*Ia);
end

function E = endemic_interior_state(s, p, c, Sus, D)
[Ia, Iu, Ra, Ru] = endemic_comps(s, p, c, Sus, D);
E = [Ia Iu s Sus Ra Ru];
end

function v = endemic_psi(sg, p, c, D)
Sa = (D - p.beta3*sg)/p.beta2;  Ia = c*(Sa + sg);  Ra = p.alpha*Ia/p.eps;
v = -p.beta2*Sa*Ia + p.delta*(Ia + Sa + Ra)*sg + p.gamma*sg - p.eps*Sa;
end

function E = endemic_aware_state(sg, p, c, D)
Sa = (D - p.beta3*sg)/p.beta2;  Ia = c*(Sa + sg);
E = [Ia 0 Sa sg p.alpha*Ia/p.eps 0];
end

function E = scan_roots(fun, a, b, state)
%SCAN_ROOTS  All sign changes of fun on a fine grid of [a,b], refined by fzero.
s = linspace(a, b, 4001);  v = arrayfun(fun, s);  E = zeros(0,6);
for i = 1:numel(s)-1
    if v(i)*v(i+1) < 0
        r = fzero(fun, [s(i) s(i+1)]);
        E(end+1,:) = state(r); %#ok<AGROW>
    end
end
end
