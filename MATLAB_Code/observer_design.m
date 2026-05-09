function output = observer_design(sys_data,ss_model,rec_data,fb_data, O_poles)

o_d_p = O_poles;

A = ss_model.system.A;
B = ss_model.system.B;
C = ss_model.system.C;
D = ss_model.system.D;

L = place(A',C',o_d_p)';


fprintf("Observer Poles:\n")
disp(eig(A-L*C))

full_sys =  reg(ss(A,B,C,D), fb_data.K, L);
t = rec_data.t_vals;

u1_m = rec_data.u1_m;
u2_m = rec_data.u2_m;


[~, ~, full_states] = lsim(full_sys,...
    [u1_m*ones(1,size(t,2));u2_m*ones(1,size(t,2))],t);


err_xb = u1_m*ones(1,size(t,2)) - full_states(:,1);
err_yb = u2_m*ones(1,size(t,2)) - full_states(:,2);



figure(7)

temp = subplot(3,1,1);
temp.Position(4) = 0.001; 
temp.XTick=[];
temp.YTick=[];
temp.Box='off';
title("Oberver Error")
hold on;
subplot(3,1,2);
plot(t, err_xb, 'r-', 'LineWidth', 1.5);
xlabel("[sec]");
ylabel("Error(Xb) [m]");

subplot(3,1,3);
plot(t, err_yb, 'b-', 'LineWidth', 1.5);
xlabel("[sec]");
ylabel("Error(Yb) [m]");
hold off;



output = struct('L',L);
end