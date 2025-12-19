%% ECE 3300 MATLAB Project

clear; clc; close all;

%% Common helpers / settings
u  = @(t) double(t >= 0);   % unit step
dt = 0.01;                  % time resolution

%% ------------------------------------------------------------
%% Part 1: Convolution
% h(t) = t [u(t) - u(t-1)]
% x(t) = t [u(t) - u(t-2)]
% y(t) = x(t) * h(t)  (continuous-time convolution approximated by dt)
%% ------------------------------------------------------------

% Time axes for x(t) and h(t)
tx = -1:dt:5;
th = -1:dt:5;

% Signals
x = tx .* (u(tx) - u(tx - 2));   % nonzero on [0,2)
h = th .* (u(th) - u(th - 1));   % nonzero on [0,1)

% Convolution time axis: spans sum of supports
ty = (tx(1) + th(1)) : dt : (tx(end) + th(end));

% Discrete convolution approximates integral via scaling by dt
y = conv(x, h) * dt;

% Plot
figure('Name','Part 1: Convolution','Color','w');

subplot(3,1,1);
plot(tx, x, 'k', 'LineWidth', 1.2);
title('x(t) = t [u(t)-u(t-2)]');
xlabel('t'); ylabel('x(t)');
grid on;

subplot(3,1,2);
plot(th, h, 'b', 'LineWidth', 1.2);
title('h(t) = t [u(t)-u(t-1)]');
xlabel('t'); ylabel('h(t)');
grid on;

subplot(3,1,3);
plot(ty, y, 'r', 'LineWidth', 1.2);
title('y(t) = x(t) * h(t)');
xlabel('t'); ylabel('y(t)');
grid on;
xlim([ty(1) ty(end)]);  % IMPORTANT: y has its own time axis


%% ------------------------------------------------------------
%% Part 2: Fourier Series + Filtering
%% ------------------------------------------------------------

% Parameters
T0 = 12;
w0 = 2*pi/T0;
N  = 120;
k  = -N:N;                % harmonics
DC = 0.50;                % duty cycle

t1 = -2*T0:dt:2*T0;       % time for synthesis/plots

% ---- (a) Fourier series coefficients a_k ----
% Given in your code:
%   a_k = -2*sin(pi*k*DC).^2 / (pi*k).^2 , for k != 0
%   a_0 = DC

ak = zeros(size(k));
nonzero = (k ~= 0);
ak(nonzero) = -2 * (sin(pi*k(nonzero)*DC).^2) ./ (pi*k(nonzero)).^2;
ak(~nonzero) = DC;

% Build synthesis matrix: exp(j*k*w0*t)
% M is (length(t1) x length(k)), ak is (length(k) x 1)
M = exp(1j*w0*(t1(:))*k);   % ensure t1 is column
x_fs = M * ak(:);

% ---- (b) Ideal low-pass / high-pass in frequency domain ----
wc = 1.3;

% Ideal LPF: |w| < wc
Hlp = double( abs(k*w0) < wc );

% Ideal HPF: |w| > wc
Hhp = double( abs(k*w0) > wc );

bk = ak .* Hlp;
ck = ak .* Hhp;

y_lp_ideal = M * bk(:);
y_hp_ideal = M * ck(:);

figure('Name','Part 2b: Ideal Filters','Color','w');
plot(t1, real(x_fs), 'LineWidth', 1.2); hold on;
plot(t1, real(y_lp_ideal), 'LineWidth', 1.2);
plot(t1, real(y_hp_ideal), 'LineWidth', 1.2);
title('Ideal Low-Pass and High-Pass Filter Outputs');
xlabel('t'); ylabel('Amplitude');
legend('x(t)', 'LPF output', 'HPF output', 'Location','best');
grid on; hold off;

% ---- (c) Non-ideal (first-order) low-pass / high-pass ----
% LPF: H(jw) = wc / (jw + wc)
% HPF: H(jw) = jw / (jw + wc)

w = k*w0;
Hnlp = wc ./ (1j*w + wc);
Hnhp = (1j*w) ./ (1j*w + wc);

dk = ak .* Hnlp;
ek = ak .* Hnhp;

y_lp_nonideal = M * dk(:);
y_hp_nonideal = M * ek(:);

figure('Name','Part 2c: Non-Ideal Filters','Color','w');
plot(t1, real(x_fs), 'LineWidth', 1.2); hold on;
plot(t1, real(y_lp_nonideal), 'LineWidth', 1.2);
plot(t1, real(y_hp_nonideal), 'LineWidth', 1.2);
title('Non-Ideal Low-Pass and High-Pass Filter Outputs');
xlabel('t'); ylabel('Amplitude');
legend('x(t)', 'Non-ideal LPF output', 'Non-ideal HPF output', 'Location','best');
grid on; hold off;
