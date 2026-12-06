% clc
% clear

for i =1:100
    avg(i)= mean(Fit(:,i));
end
 Avg= mean(avg);


% np = 20; %算TC的时候记得改
% % % 
% % Sigma = [];
% a = 0.7; %改变输入的时候记得改
% for i = 1 : np
%     for j =1 : np
%         Sigma(i,j) = a^(abs(i-j))*(2/(1-a^2)^3+(abs(i-j)-1)/(1-a^2)^2);
%     end
% end
%    Sigmainv = Qsvd(Sigma,-1);
% % % % % %   
% %    dr=0.9;
% %    t=abs(dr).^(1:np);
% %    triuP = triu(repmat(t,np,1),1);
% %    P = triuP + triuP' + diag(t);
% %   
% 
% 
% for m = 1:100
%     for j =1:100
%         
%         theta_true = Theta_true(:,m);
% 
%         hp_asym_a(j,m) =  theta_true'*theta_true/(np);
%         hp_asym_2(j,m) =theta_true'*Sigmainv*theta_true/(sum(diag(Sigmainv)));  
%         bias(j,m) = (hp_asym_a(j,m)-hp_asym_2(j,m) )^2;
%         
%     end
%         afit(m) = mean(bias(:,m));
% %        
% end
% Afit = mean(afit);
% % % 
