

gamma_1=0.05;
gamma_2=0.5;
delta=1;
theta=[1;1];
init_theta_1=[4 6];
init_theta_11=[1 4];
init_theta_2=[4 6];
init_theta_22=[10 3];
traj_t=[];
traj_theta=[];
f=12;
k=0;


for i=0:3
tspan = [i*delta (i+1)*delta];
[l,theta_2] = ode45(@(l,theta_2) -gamma_2*phi(l)*((phi(l)')*theta_2-k*sin(f*l)), tspan, init_theta_2);
[tt,theta_11] = ode45(@(tt,theta_11) -gamma_1*phi(tt)*((phi(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_11);
%[t,theta_111] = ode45(@(t,theta_11) -gamma_1*phi(t)*(phi(t)'), tspan, eye(2));
[ll,theta_22] = ode45(@(ll,theta_22) -gamma_2*phi(ll)*((phi(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_22);
[t,theta_1] = ode45(@(t,theta_1) -gamma_1*phi(t)*((phi(t)')*theta_1-k*sin(f*t)), tspan, init_theta_1);
traj_t=[traj_t; t];
traj_theta=[traj_theta; theta_1];


T1=[(theta_1(end,:))' (theta_11(end,:))']*inv([init_theta_1' init_theta_11']);
T2=[(theta_2(end,:))' (theta_22(end,:))']*inv([init_theta_2' init_theta_22']);
e1=T1*init_theta_1'-theta_1(end,:)'
e2=T2*init_theta_2'-theta_2(end,:)'
e3=T1*init_theta_11'-theta_11(end,:)'
e4=T2*init_theta_22'-theta_22(end,:)'

e=TM_1(gamma_1,2,tspan)*init_theta_1'-theta_1(end,:)'
ee=TM_1(gamma_1,2,tspan)*init_theta_11'-theta_11(end,:)'

K1=-T2*inv(T1-T2);
K2=eye(2)-K1;
init_theta_1=(K1*((theta_1(end,:))')+K2*((theta_2(end,:))'))'
 if i>=1
 init_theta_1=(double(theta_1(end,:)));
 end
 init_theta_2=init_theta_1;
 traj_t=[traj_t; t(end)];
 traj_theta=[traj_theta; init_theta_1];
end

hold on
plot(traj_t,traj_theta(:,1),'b','LineWidth',1.5)
hold on
plot(traj_t,traj_theta(:,2),'r','LineWidth',1.5)



gamma_1=0.05;
gamma_2=0.5;
delta=1;
theta=[1;1];
init_theta_1=[4 6];
init_theta_11=[1 4];
init_theta_2=[4 6];
init_theta_22=[10 3];
traj_t=[];
traj_theta=[];
f=12;
k=20;


for i=0:3
tspan = [i*delta (i+1)*delta];
[l,theta_2] = ode45(@(l,theta_2) -gamma_2*phi(l)*((phi(l)')*theta_2-k*sin(f*l)), tspan, init_theta_2);
[tt,theta_11] = ode45(@(tt,theta_11) -gamma_1*phi(tt)*((phi(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_11);
%[t,theta_111] = ode45(@(t,theta_11) -gamma_1*phi(t)*(phi(t)'), tspan, eye(2));
[ll,theta_22] = ode45(@(ll,theta_22) -gamma_2*phi(ll)*((phi(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_22);
[t,theta_1] = ode45(@(t,theta_1) -gamma_1*phi(t)*((phi(t)')*theta_1-k*sin(f*t)), tspan, init_theta_1);
traj_t=[traj_t; t];
traj_theta=[traj_theta; theta_1];


T1=[(theta_1(end,:))' (theta_11(end,:))']*inv([init_theta_1' init_theta_11']);
T2=[(theta_2(end,:))' (theta_22(end,:))']*inv([init_theta_2' init_theta_22']);
e1=T1*init_theta_1'-theta_1(end,:)'
e2=T2*init_theta_2'-theta_2(end,:)'
e3=T1*init_theta_11'-theta_11(end,:)'
e4=T2*init_theta_22'-theta_22(end,:)'

e=TM_1(gamma_1,2,tspan)*init_theta_1'-theta_1(end,:)'
ee=TM_1(gamma_1,2,tspan)*init_theta_11'-theta_11(end,:)'

K1=-T2*inv(T1-T2);
K2=eye(2)-K1;
init_theta_1=(K1*((theta_1(end,:))')+K2*((theta_2(end,:))'))'
 if i>=1
 init_theta_1=(double(theta_1(end,:)));
 end
 init_theta_2=init_theta_1;
 traj_t=[traj_t; t(end)];
 traj_theta=[traj_theta; init_theta_1];
end

hold on
plot(traj_t,traj_theta(:,1),'b--','LineWidth',1.5)
hold on
plot(traj_t,traj_theta(:,2),'r--','LineWidth',1.5)

%return
xlabel('Time') 
ylabel('Parameter estimation error')
legend('noise-free estimation of the parameter \theta^*_1','noise-free estimation of the parameter \theta^*_2','noisy estimation of the parameter \theta^*_1','noisy estimation of the parameter \theta^*_2')
grid on

set(gca,'Box','on');



%return
xlabel('Time') 
ylabel('Parameter estimation error')
legend('noise-free estimation of the parameter \theta^*_1','noise-free estimation of the parameter \theta^*_2','noisy estimation of the parameter \theta^*_1','noisy estimation of the parameter \theta^*_2')
grid on

set(gca,'Box','on');




