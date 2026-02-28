%clear; clc;

%% Dimensions
dims = [1 2 5 10 20 50 100 200 500 1000 2000 5000];

Tsim = 2*pi;
dt   = 1e-3;
t    = 0:dt:Tsim;
N    = length(t);

delta = Tsim/2;

fprintf('\nDim | Grad | DREM | FT-DREM | Reg-DREM | Ridge-DREM | Hybrid | Speed-up\n');
fprintf('--------------------------------------------------------------------------------\n');

max_time = 240*60;

for n = dims
    theta = ones(n,1);
    
    gamma1 = 2;
    gamma2 = 1;
    eps_reg = 1e-3;
    alpha = 0.5;
    
    theta_grad  = zeros(n,1);
    theta_drem  = zeros(n,1);
    theta_ft    = zeros(n,1);
    theta_reg   = zeros(n,1);
    theta_ridge = zeros(n,1);
    
    %% ====================================================================
    % 1) GRADIENT
    %% ====================================================================
    time_grad = NaN;
    tic;
    for k = 1:N
        if toc > max_time, break; end
        
        phi = generate_phi(n,t(k));
        y   = phi'*theta;
        e   = y - phi'*theta_grad;
        theta_grad = theta_grad + dt*gamma1*phi*e;
    end
    if toc <= max_time
        time_grad = toc;
    end
    
    %% ====================================================================
    % 2) STANDARD DREM
    % Paper: Aranovskiy2017, Eq (11): ˙θ̂ᵢ = γᵢφ(Yᵢ - φθ̂ᵢ)
    %% ====================================================================
    mf = zeros(n,n-1);
    time_drem = NaN;
    
    tic;
    for k = 1:N
        if toc > max_time, break; end

        phi = generate_phi(n,t(k));
        y   = phi'*theta;

        for i = 1:n-1
            mf(:,i) = mf(:,i) + dt*(-mf(:,i) + phi);
        end

        Me = zeros(n);
        Me(1,:) = phi';
        for i = 1:n-1
            Me(i+1,:) = mf(:,i)';
        end

        detMe = det(Me);                      

        if abs(detMe) > 1e-12
            adjMe = detMe * inv(Me);
            Y = adjMe * repmat(y,n,1);        
            theta_drem = theta_drem + dt*gamma1*detMe*(Y - detMe*theta_drem); 
        end
    end
    if toc <= max_time
        time_drem = toc;
    end
    
    % % ====================================================================
    % %3) FT-DREM
    % %Paper: Wang2020, Proposition 2, Eq (9): ˙θ̂ᵢ = γᵢφ⌈Yᵢ - φθ̂ᵢ⌉α
    % % ====================================================================
    mf = zeros(n,n-1);
     time_ft = NaN;

    tic;
    for k = 1:N
        if toc > max_time, break; end

        phi = generate_phi(n,t(k));
        y   = phi'*theta;

        for i=1:n-1
            mf(:,i) = mf(:,i) + dt*(-mf(:,i) + phi);
        end

        Me = zeros(n);
        Me(1,:) = phi';
        for i=1:n-1
            Me(i+1,:) = mf(:,i)';
        end

        Delta = det(Me);

        if abs(Delta) > 1e-12
            adjMe = Delta * inv(Me);
            Y = adjMe * repmat(y,n,1);

            e_vec = Y - Delta*theta_ft;      
            theta_ft = theta_ft + dt*gamma1*Delta*(sign(e_vec).*abs(e_vec).^alpha); 
        end
    end
    if toc <= max_time
        time_ft = toc;
    end
    
    % % ====================================================================
    % %4) REGULARIZED DREM
    % %Paper: Aranovskiy2022, Section IV.D, Eq (12): Φ = Q'ΛΦQ
    % % ====================================================================
    mf = zeros(n,n-1);
     time_reg = NaN;

    tic;
    for k = 1:N
        if toc > max_time, break; end

        phi = generate_phi(n,t(k));
        y   = phi'*theta;

        for i=1:n-1
            mf(:,i) = mf(:,i) + dt*(-mf(:,i) + phi);
        end

        Me = zeros(n);
        Me(1,:) = phi';
        for i=1:n-1
            Me(i+1,:) = mf(:,i)';
        end

        [V,L] = eig(Me);                     
        Lambda_diag = diag(L);
        Lambda_reg = max(Lambda_diag, eps_reg);

        Me_reg = V * diag(Lambda_reg) * V';  
        Delta_reg = det(Me_reg);

                    if abs(Delta_reg)>1e-12
            adjMe_reg = Delta_reg * inv(Me_reg);
            Y_reg = adjMe_reg * repmat(y,n,1);
            theta_reg = theta_reg + dt*gamma1*Delta_reg*(Y_reg - Delta_reg*theta_reg);
                    end
    end
    if toc <= max_time
        time_reg = toc;
    end
    
    % ====================================================================
    % mf = zeros(n,n-1);
     time_ridge = NaN;
    % 
    % tic;
    % for k = 1:N
    %     if toc > max_time, break; end
    % 
    %     phi = generate_phi(n,t(k));
    %     y   = phi'*theta;
    % 
    %     for i=1:n-1
    %         mf(:,i) = mf(:,i) + dt*(-mf(:,i) + phi);
    %     end
    % 
    %     Me = zeros(n);
    %     Me(1,:) = phi';
    %     for i=1:n-1
    %         Me(i+1,:) = mf(:,i)';
    %     end
    % 
    %     Me_ridge = Me + eps_reg*eye(n);       % Φ̃ = Φ + σI
    %     Delta_r = det(Me_ridge);
    % 
    %         if abs(Delta_r)>1e-12
    %         adjMe_r = Delta_r * inv(Me_ridge);
    %         Y_r = adjMe_r * repmat(y,n,1);
    %         theta_ridge = theta_ridge + dt*gamma1*Delta_r*(Y_r - Delta_r*theta_ridge);
    %         end
    % end
    % if toc <= max_time
    %     time_ridge = toc;
    % end
    
%% ====================================================================
% 6) HYBRID (CLEAN - Three phases, no flags)
% Paper: Hybrid2019, Eqs (12), (13), (21)
%% ====================================================================
theta1 = zeros(n,1);
theta2 = zeros(n,1);  

G1 = zeros(n,n);
G2 = zeros(n,n);
time_hybrid = NaN;
start_time = tic;

% Pre-compute constants
dt_gamma1 = dt * gamma1;
dt_gamma2 = dt * gamma2;

% Find exact index where t = delta
k_delta = round(delta / dt) + 1;  % +1 because MATLAB is 1-indexed

%% PHASE 1: Two gradient estimators from 0 to delta (0 → π)
for k = 1:k_delta
 

    if toc(start_time) > max_time
        break;
    end

    tk = t(k);
    phi = generate_phi(n, tk);
    y = phi' * theta;

    e1 = phi' * theta1 - y;
    e2 = phi' * theta2 - y;
    theta1 = theta1 - dt_gamma1 * (phi * e1);
    theta2 = theta2 - dt_gamma2 * (phi * e2);

end

%% JUMP at delta = π - Eq (18), (21)
     phi_phi_T = phi * phi';
    G1 = G1 + dt_gamma1 * phi_phi_T;
    G2 = G2 + dt_gamma2 * phi_phi_T;

    Phi1 = expm(-G1); 
    Phi2 = expm(-G2);  
    DeltaPhi = Phi2 - Phi1;
    
    theta_hybrid = DeltaPhi \ (Phi2*theta1 - Phi1*theta2);

for k = (k_delta+1):N
    if toc(start_time) > max_time
        break;
    end

    tk = t(k);
    phi = generate_phi(n, tk);
    y = phi' * theta;

    e1 = phi' * theta1 - y;
    e2 = phi' * theta2 - y;
    theta1 = theta1 - dt_gamma1 * (phi * e1);
    theta2 = theta2 - dt_gamma2 * (phi * e2);
end

if toc(start_time) <= max_time
    time_hybrid = toc(start_time);
end






    
    ratio = time_drem/time_hybrid;
    
    fprintf('%4d | %6.3f | %6.3f | %7.3f | %8.3f | %10.3f | %6.3f |  %8.3f\n',...
        n, time_grad, time_drem, time_ft, time_reg, time_ridge, time_hybrid, ratio);
end

function phi = generate_phi(n,t)
    phi = zeros(n,1);
    pairs = floor(n/2);
    
    for k = 1:pairs
        phi(2*k-1) = cos(k*t);
        phi(2*k)   = sin(k*t);
    end
    
    if mod(n,2)==1
        phi(n) = 1;
    end
end