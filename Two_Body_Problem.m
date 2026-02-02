clear; close all; clc;

%% Setting initial Values
m1=1e15;% Kg
m2=m1;% Kg

% Initial positions
R1=[-25000, 0, 0];% m
R2=[25000, 0, 0];% m

% initial velocities 
V1=[0, 1.2, .5];% m/s
V2=[0.5, 0, 0];% m/s

% Setting y0 as an initial state vector
y0 = [R1 V1 R2 V2];

% Constants 
tspan= [0 1e6]; % time from 0 to 1*10^6 seconds
G=6.6743e-11; % m^3/kg s^2  Universal Gravity constant

%% Intergrating using ODE45
[~, y] = ode45(@(t,y) twobodyODE(t, y, m1, m2, G), tspan, y0);

% Extract positions to be plotted
R1_sol = y(:,1:3);
V1_sol = y(:,4:6);
R2_sol = y(:,7:9);
V2_sol = y(:,10:12);
%% Plotting Part (A) 
figure('Name',"Plots for Part A,B,C")
subplot(2,2,1)
plot3(R1_sol(:,1), R1_sol(:,2), R1_sol(:,3),'b','LineWidth',1.3); hold on
plot3(R2_sol(:,1), R2_sol(:,2), R2_sol(:,3),'r','LineWidth',1.3); hold on 
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m1 and m2 with respect to the inertial system',FontSize=10)

%% PART(B)
% Obtaning center of mass
Rg=((m1*R1_sol)+(m2*R2_sol))/(m1+m2);

% Plotting part (B)
subplot(2,2,2)
plot3((R2_sol(:,1)-R1_sol(:,1)), (R2_sol(:,2)-R1_sol(:,2)), (R2_sol(:,3)-R1_sol(:,3)), 'r', 'LineWidth',1.3); hold on
plot3((Rg(:,1)-R1_sol(:,1)), (Rg(:,2)-R1_sol(:,2)), (Rg(:,3)-R1_sol(:,3)),'color', 'b', 'LineWidth',1.3);
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m2 and the center of gravity G with respect to m1',FontSize=10)

%% Plotting PART(C)
subplot(2,2,3)
plot3((R1_sol(:,1)-Rg(:,1)), (R1_sol(:,2)-Rg(:,2)), (R1_sol(:,3)-Rg(:,3)), 'b','LineWidth',1.3); hold on
plot3((R2_sol(:,1)-Rg(:,1)), (R2_sol(:,2)-Rg(:,2)), (R2_sol(:,3)-Rg(:,3)), 'r','LineWidth',1.3);
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m1 and m2 with respect to the center of gravity G',FontSize=10)

%% Part(D)

% setting new values 
m1=1e15;% Kg
m2=1e16;% Kg


y0 = [R1 V1 R2 V2];
% Integrate with ODE45
[t, y] = ode45(@(t,y) twobodyODE(t, y, m1, m2, G), tspan, y0);

% Extract positions
R1_sol = y(:,1:3);
R2_sol = y(:,7:9);

% New center of mass
Rg=((m1*R1_sol)+(m2*R2_sol))/(m1+m2);

%% plotting Part (D)

figure('Name',"Plots for Part D")
subplot(2,2,1)
plot3(R1_sol(:,1), R1_sol(:,2), R1_sol(:,3),'b','LineWidth',1.3); hold on
plot3(R2_sol(:,1), R2_sol(:,2), R2_sol(:,3),'r','LineWidth',1.3); hold on 
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m1 and m2 with respect to the inertial system',FontSize=10)

subplot(2,2,2)
plot3((R2_sol(:,1)-R1_sol(:,1)), (R2_sol(:,2)-R1_sol(:,2)), (R2_sol(:,3)-R1_sol(:,3)), 'r', 'LineWidth',1.3); hold on
plot3((Rg(:,1)-R1_sol(:,1)), (Rg(:,2)-R1_sol(:,2)), (Rg(:,3)-R1_sol(:,3)),'color', 'b', 'LineWidth',1.3);
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m2 and the center of gravity G with respect to m1',FontSize=10)

subplot(2,2,3)
plot3((R1_sol(:,1)-Rg(:,1)), (R1_sol(:,2)-Rg(:,2)), (R1_sol(:,3)-Rg(:,3)), 'b','LineWidth',1.3); hold on
plot3((R2_sol(:,1)-Rg(:,1)), (R2_sol(:,2)-Rg(:,2)), (R2_sol(:,3)-Rg(:,3)), 'r','LineWidth',1.3);
grid on; axis equal
xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)')
title('Movement of m1 and m2 with respect to the center of gravity G',FontSize=10)





%% ODE function
function dydt = twobodyODE(~, y, m1, m2, G)
    % Unpack state vector
    R1 = y(1:3);
    V1 = y(4:6);
    R2 = y(7:9);
    V2 = y(10:12);

    % Relative position
    R12 = R2 - R1;
    r = norm(R12);

    % Accelerations
    A1 =  G*m2*R12 / r^3;
    A2 = -G*m1*R12 / r^3;

    % Derivatives
    dydt = [V1; A1; V2; A2];
end
