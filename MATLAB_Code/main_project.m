clc; clear; close all;
% default parameters and conditions:
plate_width=.3; % m
plate_height=.2; % m
xb0=0.1; % m
yb0=0.08; % m
alpha0=0.3; % rad
beta0=0.3; % rad

% Inputs:
u1_x = 0.05; % m
u2_y = 0.08; % m

% simulation time:
sim_t = 5.000;
desired_accuracy = 0.01;

% desired state feedback poles:
K_poles = [-2,-5];

% desired observer poles:
O_poles = [-10,-8];

sys_data = system_model(plate_width,plate_height,...
                        xb0,yb0,alpha0,beta0,u1_x,u2_y,sim_t,desired_accuracy);
ss_model = system_jacobian(sys_data);
rec_data = linearization_check(ss_model,sys_data,sim_t);
fb_data = controller_design(ss_model,sys_data,rec_data,K_poles);
ob_data = observer_design(sys_data,ss_model,rec_data,fb_data,O_poles);
