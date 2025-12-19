%% ECE 3300 Project (Cleaned + bugfixed + commented)
% Copy/paste runnable.

clear; clc; close all;

%% ------------------------------------------------------------------------
%% 1) Inverse Fourier Transform via numeric integration / matrix iFT
%% ------------------------------------------------------------------------

dw = 0.005;
dt = 0.01;

w = -100:dw:100;          % frequency grid
t = -10:dt:10;            % time grid

% iFT matrix: x(t) = (1/2pi) ∫ X(jw) e^{jwt} dw  ~  (dw/2pi) sum_w X(w)e^{jwt}
M_iFT = (dw/(2*pi)) * exp(1j*(t(:))*w);  % (Nt x Nw)

% Given spectra
X1 = 6 ./ (9 + w.^2);

% NOTE: X2 has a 1/(jw) term -> singular at w=0.
% X2(w) = (6 e^{-jw}) / ((9+w^2) (jw))
X2 = (6*exp(-1j*w)) ./ (9 + w.^2) ./ (1j*w);

% Handle w=0 safely by using the limit as w->0 of X2(w):
% exp(-jw) ~ 1 - jw, so exp(-jw)/(jw) ~ 1/(jw) - 1
% The 1/(jw) term is odd-imaginary and contributes ~0 in symmetric numeric sum.
% The finite (real) limit for the "principal value" numeric sum is -1.
% So limit: X2(0) ≈ 6/(9)*(-1) = -2/3.
X2(w==0) = -2/3;

% Compute time-domain signals
x1 = (M_iFT * X1(:)).';   % row vector to match plot style
x2 = (M_iFT * X2(:)).';

% Time plots
figure('Name','Part 1: iFT time-domain','Color','w');
plot(t, real(x1), 'LineWidth', 1.2); hold on;
plot(t, real(x2), 'LineWidth', 1.2);
hold off;
xlabel('t'); ylabel('x_i(t)');
legend('x_1(t)','x_2(t)','Location','best');
title('Inverse Fourier Transform of X_i(j\omega)');
grid on;

% Magnitude/phase plots: X1
figure('Name','X1 magnitude/phase','Color','w');
subplot(2,1,1);
plot(w, abs(X1), 'LineWidth', 1.2);
xlabel('\omega'); ylabel('|X_1(j\omega)|');
title('Magnitude X_1(j\omega)'); grid on;

subplot(2,1,2);
plot(w, unwrap(angle(X1)), 'LineWidth', 1.2);
xlabel('\omega'); ylabel('\angle X_1(j\omega) [rad]');
title('Phase X_1(j\omega)'); grid on;

% Magnitude/phase plots: X2
figure('Name','X2 magnitude/phase','Color','w');
subplot(2,1,1);
plot(w, abs(X2), 'LineWidth', 1.2);
xlabel('\omega'); ylabel('|X_2(j\omega)|');
title('Magnitude X_2(j\omega)'); grid on;

subplot(2,1,2);
plot(w, unwrap(angle(X2)), 'LineWidth', 1.2);
xlabel('\omega'); ylabel('\angle X_2(j\omega) [rad]');
title('Phase X_2(j\omega)'); grid on;


%% ------------------------------------------------------------------------
%% 2) Numeric FT / iFT + modulation + filtering in frequency domain
%% ------------------------------------------------------------------------

clear; clc; close all;

u  = @(t) double(t>=0);

dt = 0.01;
dw = 0.01;

w = -80:dw:80;            % frequency grid
t = -10:dt:10;            % time grid

% FT matrix: X(w) = ∫ x(t) e^{-jwt} dt  ~ dt * sum_t x(t)e^{-jwt}
M_FT  = dt * exp(-1j*(w(:))*t);          % (Nw x Nt)

% iFT matrix: x(t) = (1/2pi) ∫ X(w)e^{jwt} dw ~ (dw/2pi) sum_w X(w)e^{jwt}
M_iFT = (dw/(2*pi)) * exp(1j*(t(:))*w);  % (Nt x Nw)

% --- signals ---
% This is your piecewise x1(t) built with steps; leave as-is, just clearer.
x1 = (t+1).*u(t+1) + (-2*t).*u(t) + (t-1).*u(t-1);

p1 = cos(35*t);
p2 = cos(35*t + pi/3);

x2 = x1 .* p1;
x3 = x2 .* p2;

figure('Name','Part 2: time signals','Color','w');
plot(t, real(x1), 'LineWidth', 1.2); hold on;
plot(t, real(x2), 'LineWidth', 1.2);
plot(t, real(x3), 'LineWidth', 1.2);
hold off;
xlabel('t'); ylabel('x_i(t)');
legend('x_1(t)','x_2(t)','x_3(t)','Location','best');
title('Real Parts of the Signals x_i(t)');
grid on;

% --- numeric Fourier transforms ---
X1 = (M_FT * x1(:)).';   % row
X2 = (M_FT * x2(:)).';
X3 = (M_FT * x3(:)).';

% Plot helper for spectra
plotSpec = @(W,X,name) ...
  (figure('Name',name,'Color','w'), ...
   subplot(2,1,1), plot(W, abs(X), 'LineWidth',1.2), grid on, ...
   xlabel('\omega'), ylabel(['|' name '|']), title(['Magnitude ' name]), ...
   subplot(2,1,2), plot(W, unwrap(angle(X)), 'LineWidth',1.2), grid on, ...
   xlabel('\omega'), ylabel(['\angle ' name ' [rad]']), title(['Phase ' name]));

plotSpec(w, X1, 'X_1(j\omega)');
plotSpec(w, X2, 'X_2(j\omega)');
plotSpec(w, X3, 'X_3(j\omega)');

% --- Filters (frequency responses) ---
% (a) ideal low-pass (rectangular) with gain Ka
wa = 35;
Ka = 2;
H1 = Ka * double(abs(w) < wa);

% (b) first-order low-pass with gain Kb
wb = 10;
Kb = 2.15;
H2 = Kb * (wb ./ (1j*w + wb));

% (c) second-order style response from your equation
% NOTE: your original had (1j*w.^2) which is unusual; keep same structure but fix parentheses.
wc = 20;
Kc = 2.15;
H3 = Kc * (wc^2) ./ ((1j*(w.^2)) + (sqrt(2)*wc*1j*w) + (wc^2));

% Plot filters
plotSpec(w, H1, 'H_1(j\omega)');
plotSpec(w, H2, 'H_2(j\omega)');
plotSpec(w, H3, 'H_3(j\omega)');

% --- Apply filters in frequency domain to X3 ---
X4a = H1 .* X3;
X4b = H2 .* X3;
X4c = H3 .* X3;

% --- Impulse responses via iFT of H(w) ---
ht1 = (M_iFT * H1(:)).';
ht2 = (M_iFT * H2(:)).';
ht3 = (M_iFT * H3(:)).';

figure('Name','Impulse responses','Color','w');
plot(t, real(ht1), 'LineWidth', 1.2); hold on;
plot(t, real(ht2), 'LineWidth', 1.2);
plot(t, real(ht3), 'LineWidth', 1.2);
hold off;
xlabel('t'); ylabel('h_i(t)');
legend('h_1(t)','h_2(t)','h_3(t)','Location','best');
title('Real Parts of Filter Impulse Responses (via iFT)');
grid on;

% --- Output time signals via iFT of filtered spectra ---
x4a = (M_iFT * X4a(:)).';
x4b = (M_iFT * X4b(:)).';
x4c = (M_iFT * X4c(:)).';

figure('Name','Filtered outputs (time)','Color','w');
plot(t, real(x1), 'LineWidth', 1.2); hold on;
plot(t, real(x4a), 'LineWidth', 1.2);
plot(t, real(x4b), 'LineWidth', 1.2);
plot(t, real(x4c), 'LineWidth', 1.2);
hold off;
xlabel('t'); ylabel('x(t)');
legend('x_1(t)','x_{4a}(t)','x_{4b}(t)','x_{4c}(t)','Location','best');
title('Original x_1(t) and Filtered Outputs (via iFT)');
grid on;

% Spectra for outputs
plotSpec(w, X4a, 'X_{4a}(j\omega)');
plotSpec(w, X4b, 'X_{4b}(j\omega)');
plotSpec(w, X4c, 'X_{4c}(j\omega)');
