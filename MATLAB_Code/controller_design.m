function output = controller_design(sys_model,sys_data,rec_data, K_poles)




e_vals = diag(eig(sys_model.system.A));
fprintf("Eigen Values:\n");
disp(e_vals');
fprintf("The most Effective Pole:")
disp(max(max(e_vals)));
time_constants = unique(abs(-1./e_vals));

fprintf("Time Constants:\n");
disp(time_constants);

[sys_z,sys_p,sys_k] = ss2zp(sys_model.system.A,...
                            sys_model.system.B,...
                            sys_model.system.C,...
                            sys_model.system.D,1);

[sys_z2,sys_p2,sys_k2] = ss2zp(sys_model.system.A,...
                            sys_model.system.B,...
                            sys_model.system.C,...
                            sys_model.system.D,2);




Q = eye(size(sys_model.system.A,1));
P = lyap(sys_model.system.A',Q);


figure(4)
subplot(1,2,1)
title("G_input1 zpk (xb)")
hold on;
plot(real(sys_z),imag(sys_z),'ro','MarkerFaceColor','r','MarkerSize',10);
plot(real(sys_p),imag(sys_p),'bx','MarkerFaceColor','b','MarkerSize',10);
plot(real(sys_k),imag(sys_k),'g^','MarkerFaceColor','g','MarkerSize',10);
xlabel("[m]")
hold off;



subplot(1,2,2)
title("G_input2 zpk (yb)")
hold on;
plot(real(sys_z2),imag(sys_z2),'ro','MarkerFaceColor','r','MarkerSize',10);
plot(real(sys_p2),imag(sys_p2),'bx','MarkerFaceColor','b','MarkerSize',10);
plot(real(sys_k2),imag(sys_k2),'g^','MarkerFaceColor','g','MarkerSize',10);
xlabel("[m]")
hold off;

if all(diag(eig(P))>=0)
    subtitle("Stable",'Color','g','FontSize',15);
    disp("System is Stable.");
else
    
    subtitle("Unstable",'Color','r','FontSize',15);
    disp("System is Unstable.");

end


figure(5);
title("Linearized system (Model) response")
t_vals=rec_data.t_vals;

 [y,~,x] = step(sys_model.system,t_vals);

subplot(2,1,1)
hold on;
plot(t_vals,y(:,1),'r-',"LineWidth",1);
plot(t_vals, y(:,2),'b-',"LineWidth",1);
ylabel("[rad]")
xlabel("[sec]")
legend('Alpha','Beta');
hold off;

subplot(2,1,2)
hold on;
plot(t_vals,x(:,1),'r-',"LineWidth",1);
plot(t_vals, x(:,2),'b-',"LineWidth",1);
ylabel("[m]")
xlabel("[sec]")
legend('Xb','Yb');
hold off;


% Task 7:
ctrb_mat = ctrb(sys_model.system.A,sys_model.system.B);

obsv_mat = obsv(sys_model.system.A,sys_model.system.C);






if rank(ctrb_mat) == size(sys_model.system.A,1)

    fprintf("\nSystem is Controllable.\n")
    disp("Rank(phi_c) = "+rank(ctrb_mat));

else

    fprintf("\nSystem is NOT Controllable.\n")
    disp("Rank(phi_c) = "+rank(ctrb_mat));
    error("\nSystem is NOT Controllable.\n");
end

if rank(obsv_mat) == size(sys_model.system.A,1)

    fprintf("\nSystem is Observable.\n")
    disp("Rank(phi_o) = "+rank(obsv_mat));
else

    fprintf("\nSystem is NOT Observable.\n")
    disp("Rank(phi_o) = "+rank(obsv_mat));
    error("\nSystem is NOT Observable.\n");
end

% Task 8:

% According to physical characteristics:
p_d = K_poles; % .1s time constant

K = place(sys_model.system.A,sys_model.system.B,p_d);

N = (sys_model.system.C*((-sys_model.system.A+sys_model.system.B*K)^-1)...
    *sys_model.system.B)^-1;



sys_ic = [sys_data.op_pts{3};sys_data.op_pts{4}];


u1_m = rec_data.u1_m;
u2_m = rec_data.u2_m;


r_i = [u1_m*heaviside(t_vals);u2_m*heaviside(t_vals)];



r = N*r_i;


A_new = sys_model.system.A-sys_model.system.B*K;

f_sys = ss(A_new,...
    sys_model.system.B,...
    sys_model.system.C,...
    sys_model.system.D);

[f_sys_response,~,f_sys_states] = lsim(f_sys,r,t_vals,sys_ic);

res_info = lsiminfo(f_sys_response,t_vals);


sys_ts = res_info.SettlingTime;











y1_sys_res = f_sys_response(round(100*sys_ts(1),0),1);
y2_sys_res = f_sys_response(round(100*sys_ts(1),0),2);

ss_err1 = rms(y1_sys_res-u1_m,"all");
ss_err2 = rms(y2_sys_res-u2_m, "all");




s_ov = res_info.Max;
s_ov_t = res_info.MaxTime;


disp("ts= "+sys_ts+" s");
disp("Overshoot= "+s_ov);
disp("Overshoot time= "+s_ov_t+" s");
disp("Alpha Steady State RMS Err= "+ss_err1);
disp("Beta Steady State RMS Err= "+ss_err2);





figure(6);


subplot(2,1,1)
title("Model+state feedback response")
hold on;
plot(t_vals, f_sys_response(:,1),'r-',"LineWidth",1);
plot(t_vals, f_sys_response(:,2),'b-',"LineWidth",1);
xlabel("[sec]")
ylabel("[rad]")
legend("Alpha","Beta");
subtitle({"ts= "+sys_ts+" s",...
         "Overshoot= "+s_ov,...
         "Overshoot time= "+s_ov_t+" s",...
         "Alpha Steady State RMS Err= "+ss_err1,...
         "Beta Steady State RMS Err= "+ss_err2});

hold off;



subplot(2,1,2)
title("Model+state feedback states")
hold on;
plot(t_vals, f_sys_states(:,1),'r-',"LineWidth",1);
plot(t_vals, f_sys_states(:,2),'b-',"LineWidth",1);
xlabel("[sec]")
ylabel("[m]")
legend("Xb","Yb");
hold off;



output = struct("K",K);

end