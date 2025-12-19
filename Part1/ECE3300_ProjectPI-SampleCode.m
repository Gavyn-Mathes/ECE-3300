%% This file contains sample code for convolution, Fourier Series, 
%  and LTI systems with Fourier Series

%%   CT Convolution
clear
clc
close all
u=@(t) double(t>=0); % define step function.  If t is a vector of times, 
                     % u(t) will be a vector of the same size with 1
                     % wherever the time is >= 0
dt = 0.01;  % define time step

% define input signal x
tx=-2:dt:5; % vector of time values at which signal x will be evaluated
x = u(tx)-u(tx-2); % evaluate signal x at times in vector tx
                   % x(t) = u(t)-u(t-2)

% define impulse response h
th=-5:dt:5; % vector of time values for h, must use same time step as x.   
h = th.*u(th)-th.*u(th-1);  % evaluate signal h
                            % h(t)=t u(t) - t u(t-1)
ty=(tx(1)+th(1)):dt:(tx(end)+th(end));  % compute time vector for convolution 
                                    % of x with h. 
y=conv(x,h)*dt;   % conv performs discrete time convolution, or equivalently
                  % polynomial multiplication.  Here we are using DT conv
                  % with a sampled CT signal to approximate continuous time 
                  % convolution.  The dt factor allows the sum to 
                  % approximate the corresponding integral.  
%%  CT Convolutions - visualize results 
                
figure
subplot(3,1,1)  % divide figure into 3x1 subplots, plot in the first subplot
plot(tx,x,'k')
xlabel('t')
ylabel('x')
title('y(t) = x(t) \ast h(t)') % we can use latex codes in figures!
subplot(3,1,2)  % second subplot
plot(th,h,'b')
xlabel('t')
ylabel('h')
subplot(3,1,3)  % third subplot
plot(ty,y,'r')
xlabel('t')
ylabel('y')
xlim([tx(1) tx(end)])  % set plot time limits to match signal x.
                       % This makes signals easy to compare, but may
                       % hide data if the time limits on the x signal
                       % are too tight.  

                       
                       
%%  Calculate signal from CT FS Coefficients.  Apply frequency Response
clear
clc
close all

u=@(t) double(t>=0); % define step function
T0=8;       % fundamental period
w0=2*pi/T0; % fundamental frequency

N=150;      % highest frequency multiple to use in FS.  Usually a couple
            % hundred works well
k=-N:1:N;   % array of indices, corresponds to k in FS sum.  
dt = 0.01;  % define time step at which signal is evaluated

% FS coefficients for square wave with T=8 (defined above) and duty cycle 0.25
DC=0.25;
ak=sin(pi*k*DC)./(pi*k);  % note that ak is undefined when k=0.  We need
                          % to fix that with the next line
ak(k==0) = DC;            % assigns value to ak for k is 0.  Leaves all
                          % other values unchanged.  

t1=-T0:dt:T0;  % vector of time values at which signal will be evaluated

M=exp(1j*w0*(t1.')*k); % This is a matrix where each entry is e^{j k w0 t)
                      % where each column corresponds to a different value
                      % of k, and each row corresponds to a different value
                      % of t.  If we multiply this matrix by a column 
                      % vector of FS coefficients corresponding to indices 
                      % k, then we will be left with a row vector containing 
                      % the signal evaluated at times t.  
x=M*(ak.');  % find x from FS coefficients
                              % this uses a matrix-vector product to
                              % compactly represent FS sum
                              % Note, x will have small nonzero imaginary
                              % parts due to roundoff error, which will throw
                              % an error while plotting.  You can ignore
                              % this error, or alternatively, plot real(x)
               
                              
% Define frequency response
% ideal wowpass filter with cutoff wc in rad/s
wc=5;
Hjw = @(w) u(w+wc)-u(w-wc);   

% Suggestion: try out different cutoff frequencies wc above and observe 
% effect on the output signal
% Alternatively, uncomment this alternative RC style filter and check 
% out the difference 
Hjw = @(w) wc./(1j.*w+wc);

% evaluate frequency response at frequencies k*w0
Hjwk = Hjw(k*w0);

% find output FS coefficients bk when input has FS coefficients ak
bk=ak.*Hjwk;

y=M*(bk.'); % find output y from FS coeff.  We can use the same matrix M 
            % from above, since we are using the same indices k and times t

%% FS - plot results
            
figure
subplot(3,1,1)
plot(t1,real(x))  % signal x should be real, but roundoff error could cause
                 % small imaginary parts.  Let's just plot the real part
xlabel('t')
ylabel('x')
title('x(t) generated from FS coefficients')

subplot(3,1,2)
wplot=linspace(-20,20,1000); % vector of frequencies for plotting H(jw)
plot(wplot,abs(Hjw(wplot))) % plot magnitude of frequency response
xlabel('\omega')
ylabel('|H(j\omega)|')
title('Frequency Response H(j\omega)')
xlim([-20 20])

subplot(3,1,3)
plot(t1,real(y))
xlabel('t')
ylabel('y')  % coule use real(y) to avoid warning. 
title('y(t) generated from FS coefficients')

