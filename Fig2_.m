y01 = 6;
y02 = 6;
gamma_1=0.3;
gamma_2=0.7;
delta=2*pi;
tt=[];
tt2=[];
ll=[];
yy_1=[];
yy_2=[];
nn=0.3;
bb=0;
aa=1;


for i=0:11
    t=[];
    l=[];
    y_1=[];
    y_2=[];
    if (i~=3) & (i~=8)
        t=[];
        l=[];
        y_1=[];
        y_2=[];
tspan = [i*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
    end
    if i==3
     tspan = [i*delta (i+1/2)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
t=[];
l=[];
y_1=[];
y_2=[];
tspan = [(i+1/2)*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, 2);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, 2);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];        
    end
    if i==8
        tspan = [i*delta (i+3/4)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
    t=[];
    l=[];
    y_1=[];
    y_2=[];
        tspan = [(i+3/4)*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, 4);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, 4);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2]; 
    end
    syms u
r_1=(-exp(-gamma_2*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta])))/(exp(-gamma_1*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta]))-exp(-gamma_2*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta])));
s_1=r_1*y_1(end)+(1-r_1)*y_2(end);
%s_1=y_1(end);
s_2=s_1;
y01=double(s_1);
y02=y01;
tt=[tt; t(end)];
yy_1=[yy_1; s_1];
yy_2=[yy_2; s_2];
end



hold on
plot(tt,yy_1,'b--','LineWidth',1.5)
xlabel('Time') 
ylabel('Parameter error')
legend('noise-free estimation of the parameter \theta^*','noisy estimation of the parameter \theta^*')
xlim([0 75.4])

y01 = 6;
y02 = 6;
gamma_1=0.3;
gamma_2=0.7;
delta=2*pi;
tt=[];
tt2=[];
ll=[];
yy_1=[];
yy_2=[];
nn=0.3;
bb=2;
aa=1;


for i=0:11
    t=[];
    l=[];
    y_1=[];
    y_2=[];
    if (i~=3) & (i~=8)
        t=[];
        l=[];
        y_1=[];
        y_2=[];
tspan = [i*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
    end
    if i==3
     tspan = [i*delta (i+1/2)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
t=[];
l=[];
y_1=[];
y_2=[];
tspan = [(i+1/2)*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, 2);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, 2);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];        
    end
    if i==8
        tspan = [i*delta (i+3/4)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, y01);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, y02);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2];
    t=[];
    l=[];
    y_1=[];
    y_2=[];
        tspan = [(i+3/4)*delta (i+1)*delta];
[t,y_1] = ode45(@(t,y_1) (-gamma_1*aa^2*sin(t)^2)*y_1+bb*gamma_1*aa*sin(t)*sin(2*t), tspan, 4);
[l,y_2] = ode45(@(l,y_2) (-gamma_2*aa^2*sin(l)^2)*y_2+bb*gamma_2*aa*sin(l)*sin(2*l), tspan, 4);
tt=[tt; t];
yy_1=[yy_1; y_1];
yy_2=[yy_2; y_2]; 
    end
    syms u
r_1=(-exp(-gamma_2*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta])))/(exp(-gamma_1*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta]))-exp(-gamma_2*int(aa^2*sin(u)^2,u,[(i)*delta (i+1)*delta])));
s_1=r_1*y_1(end)+(1-r_1)*y_2(end);
%s_1=y_1(end);
s_2=s_1;
y01=double(s_1);
y02=y01;
tt=[tt; t(end)];
yy_1=[yy_1; s_1];
yy_2=[yy_2; s_2];
end
hold on
plot(tt,yy_1,'r--','LineWidth',1.5)
xlabel('Time') 
ylabel('Parameter error')
legend('noise-free estimation of the parameter \theta^*','noisy estimation of the parameter \theta^*')
xlim([0 75.4])

grid on

set(gca,'Box','on');

grid on

set(gca,'Box','on');