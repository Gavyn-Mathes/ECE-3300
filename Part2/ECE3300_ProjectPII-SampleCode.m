%%  inverse CT Fourier Transform 
clear
clc
close all

dw = 0.005;  %frequency step size
dt = 0.01;  % time step size
w=-100:dw:100; % vector of frequencies where Fourier transform is evaluated
t=-8:dt:8;  % vector of times where time domain signal is evaluated

% Fourier Domain signal, square pulse
% X1 represents X1(jw).  It is a vector where each entry gives the value
% of X1(jw) at the frequency of the corresponding entry in vector of 
% frequencies w.  
X1 = 2*sin(w*2)./w;   % sinc in frequency domain
X1(w==0)=2*(2);       % need to set value at w=0, since previous line
                       % gives NaN (not a number) for frequency w=0.  

% Fourier Domain signal, sin(w0 t) 
w0=3;                       
X2 = zeros(size(w));                     
X2(w==(w0)) =pi/1j*(1/dw);    % impulse at w=w0
                              % To represent impulse  a*delta(w-w0)
                              % set value of Yjw at frequency w0 to 
                              % a*(1/dw), so that Riemann gives area a.  
                              % Note that value w0 must appear exactly in
                              % frequency vector w for this assignemnt to work 
X2(w==(-w0))=-pi/1j*(1/dw);   % impulse at  w=-w0


% define matrix for computing inverse CTFT using vector of frequencies w,
% spacing between frequencies dw, and vector of times t.
M_iFT=(dw/(2*pi))*exp(1j*(t')*w);   
                      % This is a matrix where each entry is 
                      % (dw/(2pi))*e^{j w t)
                      % where each column corresponds to a different value
                      % of w, and each row corresponds to a different value
                      % of t.  dw is the step size between entries in w,
                      % and corresponds to the width of the slice in a
                      % Riemann sum.  
                      % If we multiply this matrix by a column 
                      % vector of values of FT evaluated at frequencies w, 
                      % then we will be left with a row vector containing 
                      % the signal evaluated at times t. 
% Compute x(t) inverse CTFT of X(jw) using matrix multiplication.  
% The sums that occurs in the matrix multiplication are Riemann sums
% estimating the inverse Fourier transform integral at the corresponding 
% values of time in the vector t
x1=M_iFT*(X1.');
x1=x1.';  % Take transpose of x to make it a row vector again.
% Note that x will generally have nonzero imaginary parts due to roundoff error

x2=M_iFT*(X2.');
x2=x2.';

% Show the results.
figure(1)
subplot(1,1,1)
plot(t,real(x1))  % expect x1 to be real, so just plot real(x1) to get 
                  % rid of roundoff error in imaginary parts.
                  % Should check imag(x1) to make sure imaginary part 
                  % really are close to 0.  
hold on
plot(t,real(x2))
hold off
xlabel('t')
ylabel('x_i(t)')
legend('x_1(t)','x_2(t)')
title('Inverse Fourier Transform of X_i(j\omega)')

figure(2)
subplot(2,1,1)
plot(w,abs(X1))
hold on
plot(w,abs(X2))
hold off
ylim([0 4])
xlim([-10 10])
xlabel('\omega')
ylabel('|X_i(j\omega)|')
legend('|X_1(j\omega)|','|X_2(j\omega)|')
title('Magnitude and phase of X_i(j\omega)')

subplot(2,1,2)
plot(w,unwrap(angle(X1))) % angle returns angles between -pi and pi
                           % unwrap shifts individual angles by multiples
                           % of 2pi to make the phase look continuous when
                           % in crosses -pi or pi. 
hold on
plot(w,unwrap(angle(X2)))
hold off
xlabel('\omega')
ylabel('{\angle}X_i(j\omega)')
legend('\angle X_1(j\omega)','\angle X_2(j\omega)')
xlim([-10 10])




%% CT Fourier Transform, Filtering, and inverse FT
clear
clc
close all

u=@(t) double(t>=0); % define step function

dw=0.01;      %frequency step size
dt=0.01;      % time step size
w=-80:dw:80;  % vector of frequencies where Fourier transform is evaluated
t=-8:dt:8;    % vector of times where time domain signal is evaluated

%  Define a trapezoid time-domain signal
rt=1;
x1=((1/rt)*(t+rt)).*u(t+rt)+(-1/rt*t).*u(t)+(-1/rt*(t-1)).*u(t-1)+1/rt*(t-1-rt).*u(t-1-rt);

% define a sinusoid signal
x2 =0.25*cos(2*t);

% define a square pulse
x3=0.5*(u(t-3)-u(t-5));

M_FT = dt*exp(-1j*(w.')*t);  % a matrix to perform the Fourier Transform,
                   % similar to the matrix above to find the inverse FT.
                   % Note that this time columns correspond to t and rows
                   % correspond to w.  

% Find X1, the FT of x1 using matrix multiplication
X1 = M_FT*(x1.'); 
X1 = X1.';  % take transpose to make X1 a row vector.

% Fourier transform of x2
X2 = M_FT*(x2.');
X2 = X2.';

X3 = M_FT*(x3.');
X3 = X3.';



% check our result by find the iFT
M_iFT=(dw/(2*pi))*exp(1j*(t')*w);  
%x2 = M_iFT*(Xjw.');    % if all went well, this should be the same as x.  
                       


% Now let's filter x
% Define freq response for RC filter with cutoff frequency  1 rad/s
wc=1.5;
H1 = @(w) wc./(1j*w+wc);  % this is a function of variable w.  

% ideal low pass filter.
%H1 = @(w) (u(w+wc)-u(w-wc));

% compute output Y(jw)=H(jw)*X(jw)
Y1=H1(w).*X1;  % H1(w) and X1 are row vectors, where different entries 
                  % correspond to different values of w.  Entry-wise
                  % multiplication is equivalent to multiplying the
                  % functions.

% compute y1(t)
y1 = M_iFT*(Y1.');
y1=y1.';  % make y a row vector



figure(3)
subplot(2,1,1)
plot(w,abs(X1),'r')
hold on
plot(w,abs(X2),'b')
plot(w,abs(X3),'k')
plot(w,abs(Y1),'r--')
hold off
%ylim([0 5])
xlim([-15 15])
xlabel('\omega')
ylabel('magnitude of Fourier transform')
title('Magnitude and phase of X(j\omega)')
legend('|X_1(j\omega))|','|X_2(j\omega))|','|X_3(j\omega))|','|Y_1(j\omega))|')


subplot(2,1,2)
plot(w,unwrap((angle(X1))),'r') % angle returns angles between -pi and pi
                           % unwrap shifts individual angles by multiples
                           % of 2pi to make the phase look continuous
hold on
plot(w,unwrap(angle(X2)),'b')
plot(w,unwrap(angle(X3)),'k'); 
plot(w,unwrap(angle(Y1)),'r--'); 
hold off
legend('\angle X_1(j\omega)|','\angle X_2(j\omega))','\angle X_3(j\omega))','\angle Y_1(j\omega))')
xlabel('\omega')
ylabel('{\angle}X(j\omega)')
xlim([-10 10])
% Notice that the x2(t) is cos signal, so we should expect X2(jw) to 
% look like a pair of impulses.  Instead X2(jw) looks like two sincs 
% centered around w0 and -w0.  This is an artifact of the discrete method
% used to approximate the CTFT.  The cos signal is only defined for a 
% limited amount of time, so the signal is equivalent to the product of 
% the cos signal and a square pulse or window the length of the t vector, 
% resulting in the two frequency shifted sincs observed in X2(jw).  
% If you increase the timespan in the t vector, this artifact will be 
% reduced.  Note that multiplying cos times a shorter time-limited signal 
% will also result in a sinc like appearance in the Fourier domain because 
% a time-limited signal is implicitly multiplied by a window function.  
% The sinc is NOT an artifact in that case.   


figure(4)
plot(t,real(x1),'r','LineWidth',2)
hold on
plot(t,real(x2),'b','LineWidth',1)
plot(t,real(x3),'k')
plot(t,real(y1),'r--')
hold off
xlabel('t')
title(sprintf('Input x_1(t) and output y_1(t).  w_c=%.2f rad/s',wc))
legend('x_1(t)','x_2(t)','x_3(t)','y_1(t)')

