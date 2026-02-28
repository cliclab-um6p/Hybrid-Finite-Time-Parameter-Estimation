%% Compute the dynamic at a given point
function y = phi(t)
%global f0 f1 f2 m 
if (t >=0) & (t <= 2)
y1=1;
else 
    y1=0;
end
y2=exp(-0.6*t);
y=[y1;y2];
end 