
np=50;

datayu = [];
Phi = [];

for j = 1:100
     
    for i = 1:200
        
        theta_true = Theta_true(:,j);
        data = Data{1}{j}{i}(1:650);

%         yt = datayu.y;
    
        u = data.u;
        N = length(u);
        ns = N-np;
   
%         y = yt(np+1:end

  
        Esy = EstSys{1,j}{1,i};
     
        for k = 1 : np
            Phi(:,k) = u(end - ns - k + 1 : end - k);%non_window
        end
%         y = Phi*theta_true + normrnd(0,sqrt(noise_v(j)),[ns,1]);
   
        
       fity(i,j) = 100*(1-norm(Phi*theta_true-Phi*Esy)/norm(Phi*theta_true-mean(Phi*theta_true)));
%        fity(i,j) = 100*(1-norm(y-Phi*Esy)/norm(y-mean(y)));
       
        
    end

    FFit(j) = mean(fity(:,j));
 
end

Fity = mean(FFit);