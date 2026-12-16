clear
clc
close all
%% Step 1

J = 0.080; % Given value
c = 0.180; % Given value
k0 = 30.4475; % Value calculated from step 2's work

tau = @(t) 1.30*sin(4*pi*t) + 5.00*sin(32*pi*t); % represents given torque equation


odefun = @(t,y) [y(2); % first ODE (just omega)
                 (tau(t)-c*y(2)-k0*y(1))/J]; % Second ODE

tspan = [0 10]; % t is from 0 to 10
y0 = [0; 0]; % Initial theta and omega values

%% Step 2

sol_default = ode45(odefun,tspan,y0); % Default tolerances

options = odeset('RelTol',1e-8,'AbsTol',1e-10); 
sol_tight = ode45(odefun,tspan,y0,options); % Tighter tolerances

% calculates step sizes
dt_default = diff(sol_default.x); 
dt_tight = diff(sol_tight.x);

% finds the min, max, and mean of each run
[min(dt_default), mean(dt_default), max(dt_default)];

[min(dt_tight), mean(dt_tight), max(dt_tight)];

%% Step 3

t = (0:4999)/500; % creates 5,000 number vector with delta 0.002s (500Hz)

Y_default = deval(sol_default,t);
Y_tight = deval(sol_tight,t);

% vectorizes results
theta_default = Y_default(1,:);
theta_tight = Y_tight(1,:);

% finds the greatest difference of twist prediction at the respected t values
max_diff_theta = max(abs(theta_default - theta_tight));

%% Step 4

% interpolating the tighter solution
theta_interp = interp1(sol_tight.x, sol_tight.y(1,:), t);

% finds the max error between the two
interp_error = max(abs(theta_interp - theta_tight));

theta_master = theta_tight;

%% Part 5

figure;

subplot(2,1,1) % creates the first vertically stacked plot
plot(t,tau(t))
xlabel('Time (seconds)')
ylabel('Torque (N*m)')
title('Applied Torque vs Time')
grid on

subplot(2,1,2) % creates the second vertically stacked plot
plot(t,theta_master)
xlabel('Time (seconds)')
ylabel('Twist (radians)')
title('Output Twist vs Time')
grid on


% estimating peak absolute twist using a dense time grid
t_dense = linspace(0,10,100001); % creates a similar vector with a .0001 second interval


Y_dense = deval(sol_tight,t_dense); % re runs the ode
theta_dense = Y_dense(1,:); % extracts all the theta (twist) values

[peak_abs_theta, idx_peak] = max(abs(theta_dense)); % finds the max twist value
t_peak = t_dense(idx_peak);

% displays the results
fprintf('The max absolute twist is %.6f rad\n', peak_abs_theta);
fprintf('The time of the peak absolute twist is %.6f s\n', t_peak);

%% Step 6

% calculates the tangent stiffness at peak twist
u_peak = peak_abs_theta/0.12;

k_peak = (2.154176 + 0.499880*2.999800*cosh(2.999800*u_peak))/0.12;

% compares the peak stiffness to initial stiffness
stiffness_ratio = k_peak/k0;

fprintf('Tangent stiffness at peak = %.4f N.m/rad\n', k_peak);
fprintf('Stiffness ratio = %.4f\n', stiffness_ratio);

%% Part 5

%STEP 1 completed in Part 4

%STEP 2

%create vector placeholders for the different sampling datasets
N50=zeros(50);
N250=zeros(250);
N1000=zeros(1000);

%create equally spaced datasets from the master set
N50 = theta_master(1:100:5000);
N250 = theta_master(1:20:5000);
N1000 = theta_master(1:5:5000);

%create equally spaced time vectors for each dataset
t50 = t(1:100:5000);
t250 = t(1:20:5000);
t1000 = t(1:5:5000);

%STEP 3

%calculate the fourier transform from each set
Y50=fft(N50);
Y250=fft(N250);
Y1000=fft(N1000);
Ymaster=fft(theta_master);

%calculate the sampling interval
dtmaster=t(2)-t(1);
dt50=t50(2)-t50(1);
dt250=t250(2)-t250(1);
dt1000=t1000(2)-t1000(1);

%calculate the sampling frequency
fsmaster = 1/dtmaster;
fs50 = 1/dt50;
fs250 = 1/dt250;
fs1000 = 1/dt1000;

%determine the highest frequency represented (nyquist frequency)
nyquistMaster = fsmaster/2;
nyquist50 = fs50/2;
nyquist250 = fs250/2;
nyquist1000 = fs1000/2;

%STEP 4

%Use MATLAB's stem command to plot the Fourier coefficients. Use consistent axis scales to
%compare the three sampling levels, with the master signal as a reference. A harmonic with index k
%corresponds to a frequency of 𝑘/𝜏, where 𝜏 = 10 s. Identify the dominant frequency components
%and explain what happens to the 16 Hz component when the sampling frequency is too low to
%capture it.

%calculate number of harmonics
N50_harmonics = length(N50)/2;
N250_harmonics = length(N250)/2;
N1000_harmonics = length(N1000)/2;
Nmaster_harmonics = length(theta_master)/2;

% Compute Fourier coefficients for the sampling rates (formulas found in
% HW8.6b)
Bkmaster = [Ymaster(1)/2 real(Ymaster(2:Nmaster_harmonics)) ...
        real(Ymaster(Nmaster_harmonics+1))/2]/Nmaster_harmonics;
Akmaster= [-imag(Ymaster(2:Nmaster_harmonics)) 0]/Nmaster_harmonics;

Ak50 = [-imag(Y50(2:N50_harmonics)) 0]/N50_harmonics;

Bk50 = [Y50(1)/2 real(Y50(2:N50_harmonics)) ...
        real(Y50(N50_harmonics+1))/2]/N50_harmonics;

Ak250 = [-imag(Y250(2:N250_harmonics)) 0]/N250_harmonics;
Bk250 = [Y250(1)/2 real(Y250(2:N250_harmonics)) ...
         real(Y250(N250_harmonics+1))/2]/N250_harmonics;

Ak1000 = [-imag(Y1000(2:N1000_harmonics)) 0]/N1000_harmonics;
Bk1000 = [Y1000(1)/2 real(Y1000(2:N1000_harmonics)) ...
          real(Y1000(N1000_harmonics+1))/2]/N1000_harmonics;

% Calculate coefficient magnitudes
Cmaster = sqrt(Akmaster.^2 + Bkmaster(2:end).^2);
C50 = sqrt(Ak50.^2 + Bk50(2:end).^2);
C250 = sqrt(Ak250.^2 + Bk250(2:end).^2);
C1000 = sqrt(Ak1000.^2 + Bk1000(2:end).^2);

% Create frequency vectors
fmaster = (1:length(Cmaster))/10;
f50 = (1:length(C50))/10;
f250 = (1:length(C250))/10;
f1000 = (1:length(C1000))/10;

% Determine common axis limits
yMax = max([Cmaster, C50, C250, C1000]);

figure;
tiledlayout(2,2); %make graphs next to each other 

% Master signal
nexttile;
stem(fmaster,Cmaster);
title('Master Signal (500 Hz)');
xlabel('Frequency (Hz)');
ylabel('Coefficient Magnitude');
xlim([0 25]);
ylim([0 yMax*1.05]);

% N50
nexttile;
stem(f50,C50);
title('N50 (5 Hz)');
xlabel('Frequency (Hz)');
ylabel('Coefficient Magnitude');
xlim([0 25]);
ylim([0 yMax*1.05]);

% N250
nexttile;
stem(f250,C250);
title('N250 (25 Hz)');
xlabel('Frequency (Hz)');
ylabel('Coefficient Magnitude');
xlim([0 25]);
ylim([0 yMax*1.05]);

% N1000
nexttile;
stem(f1000,C1000);
title('N1000 (100 Hz)');
xlabel('Frequency (Hz)');
ylabel('Coefficient Magnitude');
xlim([0 25]);
ylim([0 yMax*1.05]);

%STEP 5

%Reconstruct each downsampled signal by adding its sine and cosine terms on the 5,000-point
%master time grid. For each sampling case, plot the reconstruction, the master response, and the
%retained sample points together. Use the same zoomed time window for all three plots.
tau=10; %period

%used formulas found in HW8.6b
fmasterApprox = Bkmaster(1)*ones(size(t));
for k=1:Nmaster_harmonics
    fmasterApprox = fmasterApprox + Akmaster(k)*sin(2*pi*k*t/tau)+Bkmaster(k+1)*cos(2*pi*k*t/tau);
end

f50Approx = Bk50(1)*ones(size(t));
for k=1:N50_harmonics
    f50Approx = f50Approx + Ak50(k)*sin(2*pi*k*t/tau)+Bk50(k+1)*cos(2*pi*k*t/tau);
end

f250Approx = Bk250(1)*ones(size(t));
for k=1:N250_harmonics
    f250Approx = f250Approx + Ak250(k)*sin(2*pi*k*t/tau)+Bk250(k+1)*cos(2*pi*k*t/tau);
end

f1000Approx = Bk1000(1)*ones(size(t));
for k=1:N1000_harmonics
    f1000Approx = f1000Approx + Ak1000(k)*sin(2*pi*k*t/tau)+Bk1000(k+1)*cos(2*pi*k*t/tau);
end

figure;
tiledlayout(3,1); %make the graphs next to each other

% N50
nexttile;
plot(t,theta_master,'k');
hold on;
plot(t,f50Approx,'r--');
stem(t50,N50,'b');
xlim([0 2]);
title('N50 Reconstruction');
legend('Master','Reconstruction','Sample Points');

% N250
nexttile;
plot(t,theta_master,'k');
hold on;
plot(t,f250Approx,'r--');
stem(t250,N250,'b');
xlim([0 2]);
title('N250 Reconstruction');
legend('Master','Reconstruction','Sample Points');

% N1000
nexttile;
plot(t,theta_master,'k');
hold on;
plot(t,f1000Approx,'r--');
stem(t1000,N1000,'b');
xlim([0 2]);
title('N1000 Reconstruction');
legend('Master','Reconstruction','Sample Points');

% STEP 6

% Calculate RMS difference between each approximation and master signal
RMS50 = rms(theta_master - f50Approx);
RMS250 = rms(theta_master - f250Approx);
RMS1000 = rms(theta_master - f1000Approx);

% Calculate RMS of original master signal
RMSmaster = rms(theta_master);

% Calculate normalized RMS error as a percentage
NRMS50 = (RMS50/RMSmaster)*100;
NRMS250 = (RMS250/RMSmaster)*100;
NRMS1000 = (RMS1000/RMSmaster)*100;

% Display results
fprintf('Normalized RMS Error: N50 = %.2f%%, N250 = %.2f%%, N1000 = %.2f%%\n', ...
    NRMS50, NRMS250, NRMS1000);