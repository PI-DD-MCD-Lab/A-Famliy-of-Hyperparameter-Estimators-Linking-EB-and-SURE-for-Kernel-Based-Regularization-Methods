% clc
% clear
close all

np = 20;
load('demo_data3it_RG.mat')
% load('d0ata.mat')

% dr = 0.95;
% 
% t = abs(dr).^(1:np);%exp(-beta*[1:nb])
% 
% for dk=1:np
%     for dj=1:np
%         K(dk,dj) = t(dk)*t(dj)*min(t(dk),t(dj))/2-min(t(dk),t(dj))^3/6;
%     end
% end

%dr = 0.9;
% 
%t = dr.^(1:np); %exp(-beta*[1:nb])
%triuK = triu(repmat(t,np,1),1);
%K = triuK + triuK' + diag(t);

% K =  diag(dr.^(1:np));
 K = eye(np,np);
% theta = mvnrnd(zeros(np,1),K);
% theta = theta';
% 
% 


%% generate Sigma (filterd white noise)
% aa = [0,0.3,0.5,0.7];
DMSE1=[];
DMSE2=[];
DMSE3 = [];
DMSE=[];
Temp_quar1=[];
Temp_quar2=[];
Temp_tr=[];
N = 2050;
Phi = [];
a = 0.3;
d = 0:(np-1);
c1 = 2 / (1 - a^2)^3;
c2 = 1 / (1 - a^2)^2;
r = a.^d .* (c1 + (d - 1) * c2);
Sigma = toeplitz(r);

cd = cond(K*Sigma);
    
for i = 1:20
  
%  Sigma = []; 
%  Phi=[];
 theta = Theta_true(1:np,i);
 sigmatrue = 1;
%  snr = theta'*Sigma*theta/sigmatrue;
%  theta = theta *sqrt(10/snr);
%    sigmatrue = 1;
%  
%  
% 
% %  
 data = Data{1}{i}{1}(1:N+np);
 
        % datayu = data(1:500);     
        % yt = datayu.y;
        
 u = data.u;
%  Nb = length(u);
%  ns = Nb-np;
               
for k = 1 : np
    Phi(:,k) = u(end - N - k + 1 : end - k);%non_window
end  

Sigma = Phi'*Phi/N;
%    theta = mvnrnd(zeros(np,1),K);
% %    theta = theta/norm(theta);
%    theta = sqrt(trace(K))*theta'/norm(theta);  
%    NM(i) = (norm(theta))^2;

    
   
%%  matrix power
    invsqrtK = Qsvd(K,-1/2);
    sqrtK =Qsvd(K,1/2);
    beta = invsqrtK*theta;
    temp = sqrtK*Sigma*sqrtK;
    temp_alpha1 =@(alpha) Qsvd(temp,1-alpha);
%     temp_alpha2 =@(alpha) Qsvd(temp,-alpha);
%     temp_alpha3 =@(alpha) Qsvd(temp,1-2*alpha);
    
%% compute eta^*_{alpha}
    temp_tr  = @(alpha) sum(diag(temp_alpha1(alpha)));
%     temp_tr2 =  sum(diag(temp_alpha2(2)));
    temp_quar1 = @(alpha) beta'*temp_alpha1(alpha)*beta;
%     temp_quar2 = @(alpha) beta'*temp_alpha2(alpha)*beta;
%     temp_quar3 = @(alpha) beta'*temp_alpha3(alpha)*beta;

    eta_alpha =@(alpha) temp_quar1(alpha)/temp_tr(alpha);
%     dmse1 = @(alpha) sigmatrue^2*temp_quar1(2).* ((1./eta_alpha(alpha))-(1./(eta_alpha(2)))).^2;
%     dmse2 = @(alpha) sigmatrue^2*(4/(eta_alpha(alpha)).^2)*temp_quar2(alpha)/temp_tr(alpha);
%     dmse3 = @(alpha) sigmatrue^3*4/((eta_alpha(alpha)).^4*N).*temp_quar1(2).*temp_quar3(alpha)/(temp_tr(alpha))^2;
%   dmse = @(alpha) dmse1(alpha)+dmse2(alpha)+dmse3(alpha);
    
    Alpha = linspace(1,2,11);
    
    for k  = 1:length(Alpha)
        alpha = Alpha(k);
%         Temp_quar1(i,k)=temp_quar1(alpha);
%         Temp_quar2(i,k)=temp_quar2(alpha);
%         Temp_tr(i,k)=temp_tr(alpha);
%         Temp_quar3(i,k)= 4*sigmatrue*temp_quar3(alpha)/(temp_tr(alpha))^2;
%         DMSE1(i,k) = dmse1(alpha)/N;
%         DMSE2(i,k) = dmse2(alpha)/N;
%         DMSE3(i,k) = dmse3(alpha)/N;
%         DMSE(i,k) = DMSE1(i,k)+DMSE2(i,k)+DMSE3(i,k); 
        eta(i,k) = eta_alpha(alpha);
%         msey(i,k) = DMSE(i,k)+np*sigmatrue-(sigmatrue^2/N)*((temp_tr(2))^2/temp_quar1(2));
    end
    
%     MDMSE1 = mean(DMSE1,1);
%     MDMSE2 = mean(DMSE2,1);
%     MDMSE3 = mean(DMSE3,1);
%     MDMSE = mean(DMSE,1);
end   

% Dmse = mean(DMSE);
% [~, min_indices] = min(DMSE, [], 2);
% figure,
% plot(Alpha,MDMSE1,'r',Alpha,MDMSE2,'g',Alpha,MDMSE,'b')
% legend('DMSE1','DMSE2','DMSE')

 data=cell(11,1);
    for ii=1:size(data,1)
        Bc{ii}=(DMSE1(:,ii));
        Vc{ii}=(DMSE2(:,ii));
        Vvc{ii}=(DMSE3(:,ii));
        Mc{ii}=(DMSE(:,ii));
    end
%      data=vertcat(Bc,Vc,Mc);

data = vertcat(Bc,Vc,Vvc,Mc);

xlab = {'1','1.1','1.2','1.3','1.4','1.5', '1.6','1.7','1.8','1.9','2'}; 

%       col=[102,255,255, 100];

col = [122,187,219,100;
       132,186,66,100;
       104,36,135,100;
       212,86,46,100];
   
col = col/255; 

patch_handles = multiple_boxplot(data',xlab,{'XR','XH','HH','XMSEY'},col');

hold on   
posi = 2:1.25:15;
line_handle = plot(posi,median(DMSE),'-*b','DisplayName', 'Median of DMSE');
[m1,ind1]= min(median(DMSE));
%      txt = num2str(alpha(ind1));
%     text(posi(ind1), m1, txt,'color','r');
text(posi(ind1),m1,'o','color','r')

set(gca, 'YScale', 'log');

% legend([patch_handles; line_handle], {'XR','XH','HH','XMSEY','Median of DMSE'});
%     res = [res,B];
%     figure, boxplot(res(:,1:11)),hold on
%      boxplot(res(:,12:22)),hold on
%      boxplot(res(:,23:33)),
%  title('S2- TC Kernel-IT3,$n=110$','interpreter','latex'),
%  xlabel('$\alpha$','interpreter','latex'),set(gca,'xticklabel',1:0.1:2),set(gca,'YScale','log'),




% figure,
% plot(Alpha,DMSE1(2,:),'r',Alpha,DMSE2(2,:),'g',Alpha,DMSE(2,:),'b')
% legend('DMSE1','DMSE2','DMSE')
% figure,
% plot(Alpha,DMSE1(3,:),'r',Alpha,DMSE2(3,:),'g',Alpha,DMSE(3,:),'b')
% legend('DMSE1','DMSE2','DMSE')
% figure,
% plot(Alpha,DMSE1(4,:),'r',Alpha,DMSE2(4,:),'g',Alpha,DMSE(4,:),'b')
% legend('DMSE1','DMSE2','DMSE')
% figure,
% plot(Alpha,Dmse)
% figure,
% plot(Alpha,DMSE(1,:),'k',Alpha,DMSE(2,:),'b',Alpha,DMSE(3,:),'g',Alpha,DMSE(4,:),'c',Alpha,DMSE(5,:),'r')