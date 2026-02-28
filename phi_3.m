%% Compute the dynamic at a given point
function y = phi_3(t)
%global f0 f1 f2 m 
if (t >=0) & (t <= 2)
y1=1;
else 
    y1=0;
end
epsilon=0.2;
B=[exp(-epsilon*(t)) 0;exp(-epsilon*(t-1)) 0;exp(-epsilon*(t-2)) 0;0 exp(-epsilon*(t)); 0 exp(-epsilon*(t-1));0 exp(-epsilon*(t-3))];
%B=[t^2 0;t^4 0;t^5 0;0 t^2;0 t^4;0 t^5];
%B=[1 0;t 0;t^2 0;0 1; 0 t;0 t^2];
%B=[1 0;t^4 0;t^5 0;0 1;0 t^4;0 t^5];
%B=eye(2)
y=B*[y1;y2];
end 

%t t^2 t^3 not working