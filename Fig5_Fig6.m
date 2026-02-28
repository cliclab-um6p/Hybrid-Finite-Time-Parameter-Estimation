%t+2t^2-t^3
%4t-t^2+2t^3

epsilon=0.1;
gamma_1=0.05;
gamma_2=0.6;
delta=1;
init_theta_1=[8 -11 5 -2 -1 4];
init_theta_11=[11 9 5 8 -8 9];
init_theta_12=[10 -6 9 8 3 10];
init_theta_13=[5 -4 5 3 6 -4];
init_theta_14=[9 -2 5 0 11 -2];
init_theta_15=[20 13 1 8 10.5 1];
init_theta_2=init_theta_1;
init_theta_21=[11 -0.5 5 8 -8 9];
init_theta_22=[10 0 9 8 3 10];
init_theta_23=[5 12 3 3 6 -4];
init_theta_24=[9 -7 5 0 11 -2];
init_theta_25=[20 6 1 8 10.5 1];
traj_t=[];
traj_theta=[];
f=40;
k=0;


for i=0:3
tspan = [i*delta (i+1)*delta];
[l,theta_2] = ode45(@(l,theta_2) -gamma_2*phi_2(l)*((phi_2(l)')*theta_2-k*sin(10*l)), tspan, init_theta_2);
[tt,theta_11] = ode45(@(tt,theta_11) -gamma_1*phi_2(tt)*((phi_2(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_11);
[tt,theta_12] = ode45(@(tt,theta_11) -gamma_1*phi_2(tt)*((phi_2(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_12);
[tt,theta_13] = ode45(@(tt,theta_11) -gamma_1*phi_2(tt)*((phi_2(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_13);
[tt,theta_14] = ode45(@(tt,theta_11) -gamma_1*phi_2(tt)*((phi_2(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_14);
[tt,theta_15] = ode45(@(tt,theta_11) -gamma_1*phi_2(tt)*((phi_2(tt)')*theta_11-k*sin(f*tt)), tspan, init_theta_15);

%[t,theta_111] = ode45(@(t,theta_11) -gamma_1*phi(t)*(phi(t)'), tspan, eye(2));
[ll,theta_21] = ode45(@(ll,theta_22) -gamma_2*phi_2(ll)*((phi_2(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_21);
[ll,theta_22] = ode45(@(ll,theta_22) -gamma_2*phi_2(ll)*((phi_2(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_22);
[ll,theta_23] = ode45(@(ll,theta_22) -gamma_2*phi_2(ll)*((phi_2(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_23);
[ll,theta_24] = ode45(@(ll,theta_22) -gamma_2*phi_2(ll)*((phi_2(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_24);
[ll,theta_25] = ode45(@(ll,theta_22) -gamma_2*phi_2(ll)*((phi_2(ll)')*theta_22-k*sin(f*ll)), tspan, init_theta_25);
[t,theta_1] = ode45(@(t,theta_1) -gamma_1*phi_2(t)*((phi_2(t)')*theta_1-k*sin(f*t)), tspan, init_theta_1);
traj_t=[traj_t; t];
traj_theta=[traj_theta; theta_1];


T1=[(theta_1(end,:))' (theta_11(end,:))' (theta_12(end,:))' (theta_13(end,:))' (theta_14(end,:))' (theta_15(end,:))']*inv([init_theta_1' init_theta_11' init_theta_12' init_theta_13' init_theta_14' init_theta_15']);
T2=[(theta_2(end,:))' (theta_21(end,:))' (theta_22(end,:))' (theta_23(end,:))' (theta_24(end,:))' (theta_25(end,:))']*inv([init_theta_2' init_theta_21' init_theta_22' init_theta_23' init_theta_24' init_theta_25']);

e1=T1*init_theta_1'-theta_1(end,:)'
e2=T2*init_theta_2'-theta_2(end,:)'
e3=T1*init_theta_11'-theta_11(end,:)'
e4=T2*init_theta_22'-theta_22(end,:)'

K1=-T2*inv(T1-T2);
K2=eye(6)-K1;
init_theta_1=(K1*((theta_1(end,:))')+K2*((theta_2(end,:))'))';
 if i>=1
 init_theta_1=(double(theta_1(end,:)));
 end
 init_theta_2=init_theta_1;
 traj_t=[traj_t; t(end)];
 traj_theta=[traj_theta; init_theta_1];
end


theta_true=[-1 4 -5 10 -2 4];



% for i=1:6
%     hold on
%     plot(traj_t,traj_theta,'b--','LineWidth',1)
% end

min(eig(integral(@phi_22, 0, 1, 'ArrayValued', 1)))




for i=1:6
traj_theta(:,i)=traj_theta(:,i)+theta_true(i);
end


%exp(-epsilon*(abs(traj_t(k)))^2) 0;exp(-epsilon*(abs(traj_t(k)-0.1))^2) 0;exp(-epsilon*(abs(traj_t(k)-0.2))^2) 0

b1=[];
b2=[];
b3=[];
b4=[];
for k=1:length(traj_t)
b1 =[b1 theta_true(1)*exp(-epsilon*(abs(traj_t(k)))^2)+theta_true(2)*exp(-epsilon*(abs(traj_t(k)-0.1))^2)+theta_true(3)*exp(-epsilon*(abs(traj_t(k)-0.2))^2)];
b3=[b3 traj_theta(k,1)*exp(-epsilon*(abs(traj_t(k)))^2)+traj_theta(k,2)*exp(-epsilon*(abs(traj_t(k)-0.1))^2)+traj_theta(k,3)*exp(-epsilon*(abs(traj_t(k)-0.2))^2)];

b2 =[b2 theta_true(4)*exp(-epsilon*(abs(traj_t(k)))^2)+theta_true(5)*exp(-epsilon*(abs(traj_t(k)-0.1))^2)+theta_true(6)*exp(-epsilon*(abs(traj_t(k)-0.2))^2)];
b4=[b4 traj_theta(k,4)*exp(-epsilon*(abs(traj_t(k)))^2)+traj_theta(k,5)*exp(-epsilon*(abs(traj_t(k)-0.1))^2)+traj_theta(k,6)*exp(-epsilon*(abs(traj_t(k)-0.2))^2)];
end

figure()
plot(traj_t,b1,'r--','LineWidth',1.5)
hold on
plot(traj_t,b3,'b--','LineWidth',1.5)
xlabel('Time') 
ylabel('Parameter estimator')
legend('Unknown parameter \theta^*_1(t)', 'Estimator \theta_1(t)')
grid on

set(gca,'Box','on');

figure()
plot(traj_t,b2,'r--','LineWidth',1.5)
hold on
plot(traj_t,b4,'b--','LineWidth',1.5)
xlabel('Time') 
ylabel('Parameter estimator')
legend('Unknown parameter \theta^*_2(t)', 'Estimator \theta_2(t)')
grid on

set(gca,'Box','on');



for alpha=-5:0.1:5
    for beta=-5:0.1:5
a=eig([-1 alpha;beta -1]);
if (a(1) < 0) & (a(2)<0 )
    [alpha,beta]
end
    end
end






min(eig(integral(@phi_22, 0, 1, 'ArrayValued', 1)))
