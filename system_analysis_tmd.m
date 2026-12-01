% A matlab program to plot the theoretical response of the building in the
% 1A vibration lab.
% Based on code written by Penny Cox, now maintained by Aidan Reilly.
%  Tidied up by Jim Woodhouse October 2012
% Code applied by Yitian Chen November 2026


close all
clear all

%  USER MUST SET TWO VALUES TO DETERMINE PLOT OPTIONS

% Set value for plottype as follows:
%       1 -> use 'ezplot' to plot a graph on normal axis (in rad/s)
%       2 -> produce a semilog plot (in Hz)
%       3 -> produce a graph on linear axis using 'plot' (in Hz)
plottype=1;

% Set value to be positive to produce plots of the modeshapes
modeshape_visualisation = 0;

m = 1.83; % mass of one floor
L = 0.2; % length
N = 3; % number of degrees of freedom
b = 0.08; % width
E = 210E9; % Young's Modulus
d = 0.001; % thickness
I = b*d*d*d/12; % second moment of area
k = (24*E*I)/(L*L*L); % static stiffness for each floor

M = m*eye(N); % create the mass matrix
K = k*[2 -1 0;-1 2 -1;0 -1 1]; % create the stiffness matrix

% Modified the M and K matrices above to include the effect of mass
% absorbers on each floor

% Frame damping
[V0, D0] = eig(K, M);
w0 = sqrt(diag(D0));
zeta = 0.01;
C = M * V0 * diag(2*zeta*w0) * V0' * M;


% Absorber mass at each floor
m_abs = [0.15, 0.15, 0.15];

% Absorber property matrix of rows, following the convention [floor, absorber mass,
% stiffness, damping factor]. 

absorbers = [ 3, m_abs(3), m_abs(3) * w0(1)^2, 0.9; % floor 3 tuned to mode 1
    2, m_abs(2), m_abs(2) * w0(3)^2, 3.6; % floor 2 tuned to mode 3
    1, m_abs(1), m_abs(1) * w0(2)^2, 5.0;]; % floor 1 tuned to mode 2




% Add the absorber properties to M and K matrices one at a time

for j = 1:size(absorbers, 1)

    floor = absorbers(j, 1);
    absorber_mass = absorbers(j, 2);
    absorber_stiffness = absorbers(j, 3);
    absorber_damping = absorbers(j, 4);

    i = size(M, 1) + 1; % index of absorber DOF

    M(i, i) = absorber_mass; 
    K(i, i) = absorber_stiffness;
    K(floor, floor) = K(floor, floor) + absorber_stiffness;
    K(i, floor) = -absorber_stiffness;
    K(floor, i) = -absorber_stiffness;
    C(i, i) = absorber_damping;
    C(floor, floor) = C(floor, floor) + absorber_damping;
    C(i, floor) = -absorber_damping;
    C(floor, i) = -absorber_damping;

end

N = size(M, 1); % should be 6 DOF with 3 floors and 3 absorbers

F = zeros(N, 1); % force vector

F(1) = 1; % unit force applied to floor 1

[V,D] = eig(K,M);
syms w;

for imode=1:N
  freqs(imode) = sqrt(D(imode,imode));
end

%  Print natural frequencies and mode vectors in command window
hertz = freqs/(2*pi)
modeshapes = V

B = K + 1i*w*C - ((w*w)*M);
% harmonic solution for unit force at floor 1
disp = (inv(B))*F;

%start of ezplot section
if (plottype == 1)
  hold on
  
  ifloor=1;
  ezplot(abs(disp(ifloor)), [0, 130]);
  set(findobj('Type','line'),'Color','k')
  ifloor=2;
  ezplot(abs(disp(ifloor)), [0, 130]);
  set(findobj('Type','line','Color','b'),'Color','g')
  ifloor=3;
  ezplot(abs(disp(ifloor)), [0, 130]);
  set(findobj('Type','line','Color','b'),'Color','r')
  
  set(findobj('Type','line','Color','k'),'Color','b')
  
  set(findobj('Type','line'),'LineStyle','-')

  legend('Floor 1', 'Floor 2', 'Floor 3', 'Location', 'best')
end

% Calculate frequency response functions
all_disp = [];
for w = 1:130;
  B = K + 1i*w*C - ((w*w)*M);
  % harmonic solution for unit force at floor 1
  disp = (inv(B))*F;
  all_disp = [all_disp disp];
end
w = 1:130;

% Log plot
if (plottype == 2)
  semilogy((w./(2*pi)),abs(all_disp),'-');

% Linear plot
elseif (plottype == 3)
  plot((w./(2*pi)),(abs(all_disp)),'-');
end

% Plot modeshapes

if (modeshape_visualisation > 0 )
  V = [0 0 0; V];
  V_ = V + 0.25;
  V = V - 0.25;
  for imode=1:3
    figure
    axis([-5 5 0 3.5])
    title1 = ['Mode ' int2str(imode)];
    title(title1)
    hold on
    plot((V(:,imode)),([0 1 2 3]))
    plot([0 0 0 0],[0 1 2 3],'k')
    plot((V_(:,imode)),([0 1 2 3]))
    for jmode=1:3
      plot([V(jmode+1,imode) V_(jmode+1,imode)],[jmode jmode])
    end
  end
end

% Impulse response: unit impulse on floor 1
A = [zeros(N) eye(N); -M\K -M\C];    
t = linspace(0, 10, 5001);           
y0 = [zeros(N,1); M\F];              
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-10);
[~, y] = ode45(@(t, y) A*y, t, y0, opts);

figure
plot(t, y(:, 1:3))
xlabel('Time (s)')
ylabel('Displacement (m)')
title('Response to a unit impulse on floor 1')
legend('Floor 1', 'Floor 2', 'Floor 3')

% Step response: constant unit force on floor 1
[~, y_step] = ode45(@(t, y) A*y + [zeros(N,1); M\F], t, zeros(2*N,1), opts);

figure
plot(t, y_step(:, 1:3))
xlabel('Time (s)')
ylabel('Displacement (m)')
title('Response to a unit step force on floor 1')
legend('Floor 1', 'Floor 2', 'Floor 3')

% Frequency-domain amplitude of the impulse and step responses via FFT
dt = t(2) - t(1);                    % sample interval
n_fft = numel(t);
f = (0:n_fft-1)/(n_fft*dt);          % frequency axis (Hz)
keep = f <= 130/(2*pi);              % same range as the plots above

% Multiply by dt so the FFT approximates the continuous Fourier transform
Y_imp = fft(y(:, 1:3))*dt;

figure
plot(f(keep), abs(Y_imp(keep, :)))
xlabel('Frequency (Hz)')
ylabel('Displacement amplitude')
title('FFT of the impulse response (unit impulse on floor 1)')
legend('Floor 1', 'Floor 2', 'Floor 3')
fig_dir = fileparts(mfilename('fullpath'));
theme(gcf, 'light')                  % save with a white background
exportgraphics(gcf, fullfile(fig_dir, 'fft_impulse_response.png'), 'Resolution', 300)

% The step response settles at the static deflection rather than zero, so
% subtract it first to avoid a large DC term and spectral leakage
x_static = (K\F).';
Y_step = fft(y_step(:, 1:3) - x_static(1:3))*dt;

figure
plot(f(keep), abs(Y_step(keep, :)))
xlabel('Frequency (Hz)')
ylabel('Displacement amplitude')
title('FFT of the step response (unit step force on floor 1, static deflection removed)')
legend('Floor 1', 'Floor 2', 'Floor 3')
theme(gcf, 'light')
exportgraphics(gcf, fullfile(fig_dir, 'fft_step_response.png'), 'Resolution', 300)