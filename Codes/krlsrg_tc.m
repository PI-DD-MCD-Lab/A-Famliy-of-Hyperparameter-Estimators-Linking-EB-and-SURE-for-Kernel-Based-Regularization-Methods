function krlsrg_tc(Data,Theta_true,sigma_true,whichinput,samplesize,range, NonZ,np,kernel,p,MC)

% load(datapath);
% path = fileparts(datapath);

if isa(Data{1}, 'cell')
    Data = Data{whichinput};
end

delay = 1;

lob = range(1);
upb = range(2);


Hp = [];
Sigma = [];
Fit = [];
Dof = [];
EstSys = {};

% 将它转成字符串
p_string = [];
for k = 1 : length(p)
    eval(['EstSys_' num2str(abs(p(k))*10) '=' '[' ']' ';']);
    p_string = [p_string '_' num2str(p(k))];
end

%


for j = lob:upb

        theta_true = Theta_true(:,j);
        Sigma_true = sigma_true(whichinput, j);

    for i = 1:MC
         disp(['input:' int2str(whichinput) ' ' 'samplesize:' int2str(samplesize) ' ' 'Loop: ',int2str(j) ' ' 'MC:', int2str(i)])
       
       

        switch NonZ

            case 'nonwin'
                if isa(Data{j}{i}, 'numeric') == 1 
                    data = Data{j}{i}(1:samplesize-np,:);
                elseif isa(Data{j}{i}, 'iddata') == 1 
                    data = Data{j}{i}(1:samplesize);
                end

            case 'zero'

                data = Data{j}{i}(1:samplesize);
                data = [iddata(zeros(np,1),zeros(np,1)); data]; % the unknwon inputs
                %     are set to zero.

        end
        
        
       
        
          tic
     
           
        [hpini, Rt, sigma,lb,ub,Phi] = ini_rfir_miso(data,np,kernel,p,theta_true);
        ff = @(x)nglglklhd_simp(x,Rt,np, kernel,Sigma_true ,lb,ub,p,theta_true);
        [hp, obj, exflg] = fminsearch(ff,hpini);           
        [~, ~, xest, dof] = nglglklhd_simp(hp,Rt, np, kernel,Sigma_true,lb,ub,p,theta_true);
        fit = gof(theta_true,xest);
        fity = 100*(1-norm(Phi*theta_true-Phi*xest)/norm(Phi*theta_true-mean(Phi*theta_true)));
%                 Hp = [Hp,hp]';
%                 Fit = [Fit,fit]';
%                 Dof = [Dof,dof]';
        Hp(:,i,j) = hp;
        Fit(i,j) = fit;
        Fity(i,j) = fity;
        Dof(i,j) = dof;
        Sigma(i,j) = sigma;
        EstSys{1,j}{1,i} = xest;
%          Hp{i,j} = hp;
%         Fit{i,j} = fit;
%         Dof{i,j} = dof;
%         Sigma{i,j} = sigma;
%         EstSys{1,j}{1,i} = xest;          
%        

          
          toc
    end
Info = ['The result is produced for the input ' int2str(whichinput) ', samplesize ' int2str(samplesize) ',NonZ ' NonZ ',NoSys ' int2str(lob) '-' int2str(j) ', MonC' int2str(MC) ', by the tuning methods p-index with values ' p_string];
filename = ['rt_IT_' int2str(whichinput)  '_sz_' int2str(samplesize) '_NonZ_' NonZ '_NoSys_' int2str(lob) '-' int2str(j) '_MonC_' int2str(MC) '_p-index' p_string];

save([filename '.mat'],'Info','EstSys','Sigma','Hp','Dof','Fit')

    if j > lob

    filename_del = ['rt_IT_' int2str(whichinput)  '_sz_' int2str(samplesize) '_NonZ_' NonZ '_NoSys_' int2str(lob) '-' int2str(j - 1) '_MonC_' int2str(MC) '_p-index' p_string];
    delete([filename_del '.mat'])

    end
end



function [hpini, Rt, sigma, lb, ub,Phi] = ini_rfir_miso(data,np,kernel,p,theta_true)

% construct the regression matrix Phi for sys-id
[Rt, sigma,Phi] = qrfactor_Phi(data,np);


% Initialize the prior hyperparameter

hpini = [];
tol = sqrt(eps);

switch kernel
    case 'RG'
        beta = 1;
        lb = -inf;
        ub = +inf;
    case 'TC'
        lb = [0.75 -inf]';
        ub = [0.98 +inf]';
end

beta =[0.6:0.05:0.9 0.95]';
hpr = [-3 : 1 : 5];
obj = zeros(size(beta,1),size(hpr,2));
for nj = 1:size(beta,1)
    for nm = 1:size(hpr,2)
        hpstart = [beta(nj)*ones(1,~sum(strcmp(kernel, {'CS', 'RG'})))  hpr(nm)]';
        obj(nj,nm) = nglglklhd_simp(hpstart,Rt,np,kernel,sigma,lb,ub,p,theta_true);
    end
end

[~, ind_bbeta] = min(obj(:));
[indr, indc] = ind2sub([nj nm],ind_bbeta);
hptmp = [beta(indr)*ones(1,~sum(strcmp(kernel, {'CS', 'RG'})))  hpr(indc)]';

hpini = [hpini; hptmp];


function [Rt, sigma, Phi] = qrfactor_Phi(data,np)

y = data.y;
u = data.u;
ns = length(u) - np;
Phi = zeros(ns,np);
for j = 1 : np
    Phi(:,j) = u(end - ns - j + 1 : end - j);
end

y = y(np + 1:end);    

    % Calculate the QR factor of Phi and y
    Rt = triu(qr([Phi y]));
    try
        Rt = Rt(1:np+1,:);
    catch
        Rt = [Phi' y];
    end
% Calculate the variance of the measurement noise

X = (Rt(:,1:np)'*Rt(:,1:np))\Rt(:,1:np)'*Rt(:,end);
sigma  = sum((Rt(:,end)-Rt(:,1:np)*X).^2)/(ns-np);

function [obj, condNb, xest, dof] = nglglklhd_simp(hp,Rt,np, kernel,sigma,lb,ub,p,theta_true)

warning('off', 'MATLAB:nearlySingularMatrix');

cond_flag = 1;
chol_flag = 1;

P = zeros(np);
    
    
ini_flag = sum(hp<=ub) + sum(hp>=lb);
    if ini_flag ~= 2*length(hp)
        ini_flag = 0;
    end
    
    switch kernel
       case 'RG'
            
           P = eye(np);
%            dr=0.9;
%            t=abs(dr).^(1:np);
%            triuP = triu(repmat(t,np,1),1);
%            P = triuP + triuP' + diag(t);
%       
        case 'TC'
            
            t=abs(hp(1)).^(1:np); %exp(-beta*[1:nb])
            triuP = triu(repmat(t,np,1),1);
            P = triuP + triuP' + diag(t);
   
    end
     
    if cond(P) > 1e+100
        cond_flag = 0;
    end
   
    
    try
         P_chol = chol(P)' * sqrt(exp(hp(end)));
    catch
         chol_flag = 0;
%         P_chol = chol(P+1e-4*eye(np))'*sqrt(exp(hp(end)));
    end
%    P_chol = chol(P)' * sqrt(exp(hp(end)));
   
    


if ini_flag == 0
    obj = inf;
    return;
end

R1 = real(triu(qr([Rt(:,1:np)*P_chol Rt(:,np+1); sqrt(sigma)*eye(np) zeros(np,1)])));
R = R1(1:np+1,:);
R1 = R(1:np,1:np);
R2 = R(1:np,np+1);
clear R;


R1inv = eye(np)/R1; % R1^{-1}
temp = R1\R2;
% calculate Qinv_alpha
% p = 2.1;
Lphi = P_chol'*Rt(1:np,1:np)';
Lphiinv = eye(np)/Lphi;

if chol_flag ~=1|| cond_flag ~= 1 
    obj = 1/eps;
else
    if p == 0
        Phiphi = Rt(1:np,1:np)'*Rt(1:np,1:np);
        R1sqinv = R1inv*R1inv';
        A = P_chol*R1sqinv*P_chol';
        obj = theta_true'*Phiphi*A*Phiphi*A*Phiphi*theta_true ...
            - 2*theta_true'*Phiphi*A*Phiphi*theta_true ...
            - 2*sigma^2*sum(R1inv(:).^2) + sigma^3*sum(R1sqinv(:).^2); 
    else    
        R1_alpha = Qsvd(R1'*R1,2-p);
        R1inv_alpha = Qsvd(R1inv*R1inv',p-1);                                                                                                                                                                     
        bias = temp'*R1_alpha*(Lphiinv'*Lphiinv)*temp;

        if p ==1
            obj = bias + 2*sum(log(abs(diag(R1))));
        else
            obj = bias + (p./(p-1))*sigma^(1-p)*np -(p./(p-1))*sum(diag(R1inv_alpha));
        end
    end
end
if nargout >1
    condNb = cond((R1'*R1));
    xest = P_chol/R1*R2;
    dof = np - sigma*sum(R1inv(:).^2);
end

























