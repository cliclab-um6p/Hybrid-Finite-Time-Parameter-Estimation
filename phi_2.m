%% Compute the dynamic at a given point
function y = phi_2(t)
epsilon=0.1;
%global f0 f1 f2 m 
if (t >=0) & (t <= 1)
y1=4;
else 
    y1=0;
end
y2=4*exp(-10*t);
%y2=exp(-0.6*t);
B=[t 0;t^2 0;t^3 0;0 t; 0 t^2;0 t^3];
%B=[t^2 0;t^4 0;t^5 0;0 t^2;0 t^4;0 t^5];
B=[1 0;t 0;t^2 0;0 1; 0 t;0 t^2];
%B=[1 0;t^4 0;t^5 0;0 1;0 t^4;0 t^5];
%B=eye(2)
%B=[exp(-epsilon*(abs(t))^2) 0;exp(-epsilon*(abs(t-5))^2) 0;exp(-epsilon*(abs(t-10))^2) 0;0 exp(-epsilon*(abs(t))^2); 0 exp(-epsilon*(abs(t-5))^2);0 exp(-epsilon*(abs(t-10))^2)];
%B=[exp(-epsilon*(abs(t))^2) 0;exp(-epsilon*(abs(t-1))^2) 0;exp(-epsilon*(abs(t-2))^2) 0;0 exp(-epsilon*(abs(t))^2); 0 exp(-epsilon*(abs(t-1))^2);0 exp(-epsilon*(abs(t-2))^2)];
B=[exp(-epsilon*(abs(t))^2) 0;exp(-epsilon*(abs(t-0.1))^2) 0;exp(-epsilon*(abs(t-0.2))^2) 0;0 exp(-epsilon*(abs(t))^2); 0 exp(-epsilon*(abs(t-0.1))^2);0 exp(-epsilon*(abs(t-0.2))^2)];
y=B*[y1;y2];
%y=[y1;y2];
end 

%t t^2 t^3 not working