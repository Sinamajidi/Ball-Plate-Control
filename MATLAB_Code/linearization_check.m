function output = linearization_check(state_space,sys_data, sim_t)
% Task 5:

sys_ss_model = state_space.system;


u1_m = sys_data.u1_m;
u2_m = sys_data.u2_m;


%% System Parameters
m_b = 0.11;
r_b = 0.02;
I_b = 1.76e-5;
g = 9.81;

% Combined inertia term
J = m_b + I_b/r_b^2;

%% Initial Conditions
% State vector: [x_b, y_b, x_dot_b, y_dot_b, alpha, beta, alpha_dot, beta_dot]
x0 = [
    u1_m;    % x_b: Initial x position  (random)
    u2_m;    % y_b: Initial y position (random)
    0.0;     % x_dot_b: Initial x velocity
    0.0;     % y_dot_b: Initial y velocity
    sys_data.op_pts{3};     % alpha: Initial tilt angle around x
    sys_data.op_pts{4};    % beta: Initial tilt angle around y
    0.0;     % alpha_dot: Initial angular velocity around x
    0.0      % beta_dot: Initial angular velocity around y
];

%% Dynamics Function
function dx = ball_plate_dynamics(t, x, params)
    % Extract states
    x_b = x(1);
    y_b = x(2);
    x_dot_b = x(3);
    y_dot_b = x(4);
    alpha = x(5);
    beta = x(6);
    alpha_dot = x(7);
    beta_dot = x(8);
    
    % Extract parameters
    m_b = params.m_b;
    r_b = params.r_b;
    g = params.g;
    J = params.J;
    
    % dynamics equations
    % x-axis dynamics: J * x_ddot = m_b * (x_b * alpha_dot^2 + y_b * alpha_dot * beta_dot) + m_b * g * sin(alpha)
    x_ddot_b = (m_b * (x_b * alpha_dot^2 + y_b * alpha_dot * beta_dot) + m_b * g * sin(alpha)) / J;
    
    % y-axis dynamics: J * y_ddot = m_b * (y_b * beta_dot^2 + x_b * alpha_dot * beta_dot) + m_b * g * sin(beta)
    y_ddot_b = (m_b * (y_b * beta_dot^2 + x_b * alpha_dot * beta_dot) + m_b * g * sin(beta)) / J;
    
    % damped dynamics for the plate angles
    k_alpha = 0.5;  % Spring constant for alpha
    c_alpha = 0.3;  % Damping for alpha
    k_beta = 0.5;   % Spring constant for beta
    c_beta = 0.3;   % Damping for beta
    
    alpha_ddot = -k_alpha * alpha - c_alpha * alpha_dot;
    beta_ddot = -k_beta * beta - c_beta * beta_dot;
    
    % State derivatives
    dx = zeros(8,1);
    dx(1) = x_dot_b;
    dx(2) = y_dot_b;
    dx(3) = x_ddot_b;
    dx(4) = y_ddot_b;
    dx(5) = alpha_dot;
    dx(6) = beta_dot;
    dx(7) = alpha_ddot;
    dx(8) = beta_ddot;
end
%% Simulation Parameters
t_vals = [0:sys_data.desired_accuracy:sim_t];  % Simulation time (seconds)
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);

%% Pack parameters
params.m_b = m_b;
params.r_b = r_b;
params.I_b = I_b;
params.g = g;
params.J = J;

%% Solve ODE
[~, x] = ode45(@(t,x) ball_plate_dynamics(t, x, params), t_vals, x0, options);

%% Extract states
x_b_sys = x(:,1);
y_b_sys = x(:,2);
alpha_sys = x(:,5);
beta_sys = x(:,6);















ic = [sys_data.op_pts{3};sys_data.op_pts{4}];
model_response = lsim(sys_ss_model,[.05*heaviside(t_vals);...
                              .08*heaviside(t_vals)],t_vals,ic);


abs_err_alpha = mean((model_response(:,1)-alpha_sys)*100/...
    model_response(:,1),"all");
abs_err_beta = mean((model_response(:,2)-beta_sys)*100/...
    model_response(:,2),"all");
rel_err_alpha = mean(1e-6*abs(alpha_sys)/...
    (abs(alpha_sys-model_response(:,1))-1e-6),"all");
rel_err_beta = mean(1e-6*abs(beta_sys)/...
    (abs(beta_sys-model_response(:,2))-1e-6),"all");
max_err_alpha = max((model_response(:,1)-alpha_sys)*100/...
    model_response(:,1),[],"all");
max_err_beta = max((model_response(:,2)-beta_sys)*100/...
    model_response(:,2),[],"all");
rms_err_alpha = rms((model_response(:,1)-alpha_sys)*100/...
    model_response(:,1),"all");
rms_err_beta = rms((model_response(:,2)-beta_sys)*100/...
    model_response(:,2),"all");

figure(3)
subplot(3,1,1)
title("Model vs System (Linearized vs Non-linear system) response")
subtitle({"Mean Alpha Abs Err (%): "+abs_err_alpha;...
          "Mean Beta Abs Err: (%)"+abs_err_beta;...
          "Mean Alpha Rel Err: "+rel_err_alpha;...
          "Mean Beta Rel Err: "+rel_err_beta})
hold on;
grid on;
plot(t_vals,model_response(:,1),'r-', 'LineWidth', 1.5);
plot(t_vals,model_response(:,2),'b-', 'LineWidth', 1.5);
ylabel("[rad]")
xlabel("[sec]")
legend("model response (Alpha)","model response (Beta)");
hold off;



subplot(3,1,2);
title("non-linear system states")
hold on;
plot(t_vals, x_b_sys, 'r-', 'LineWidth', 1.5);
plot(t_vals, y_b_sys, 'b-', 'LineWidth', 1.5);
grid on;
xlabel('[sec]');
ylabel('[m]')
legend("System Xb","System Yb")
hold off


subplot(3,1,3);
title("non-linear system response")
hold on;
plot(t_vals, alpha_sys, 'r-', 'LineWidth', 1.5);
plot(t_vals, beta_sys, 'b-', 'LineWidth', 1.5);
grid on;
xlabel('[sec]');
ylabel('[rad]')
legend("System Alpha","System Beta")
hold off



disp("--- Quantitative Metrics ---");
disp("Max Error for Alpha: "+max_err_alpha);
disp("Max Error for Beta: "+max_err_beta);
disp("RMS Error for Alpha: "+rms_err_alpha);
disp("RMS Error for Beta: "+rms_err_beta);

disp("When rms errors for all outputs are less than a threshold (say 0.5)");

if (rms_err_alpha < 0.5 && rms_err_beta < 0.5)
disp("where we can now say that linearization is valid.")
disp("----------------------------");
else

disp("where we can now say that linearization is NOT valid.")
disp("----------------------------");
error("linearization is not valid. program halted.")

end



output = struct("t_vals",t_vals,...
                "xb_t",x_b_sys,...
                "yb_t",y_b_sys, ...
                "u1_m",u1_m,...
                "u2_m",u2_m);

end



