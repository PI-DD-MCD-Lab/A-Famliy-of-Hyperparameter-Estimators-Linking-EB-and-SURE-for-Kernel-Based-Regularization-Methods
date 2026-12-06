clear
close all
load('data3its_RG.mat')
np = 20;
alpha = [1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2];
% alpha = [1,1.1,1.3,1.5,1.7,1.9,2];
sample_size=[80,140,380];

% 预分配结果数组
MSEg = zeros(length(sample_size), length(alpha));
MSEy = zeros(length(sample_size), length(alpha));
eachmse1 = zeros(length(alpha), 100);
eachmse2 = zeros(length(alpha), 100);
eachmsecorss = zeros(length(alpha), 100);
eachSMSEg = zeros(length(alpha), 100);
eachSMSEy = zeros(length(alpha),100);

% 预分配临时数组
mse1 = zeros(100,100);
mse2 = zeros(100,100);
msecorss = zeros(100,100);
SMSEg = zeros(100,100);
SMSEy = zeros(100,100);

for l = 1:length(sample_size)
    fprintf('Processing sample size %d (%d/%d)\n', sample_size(l), l, length(sample_size));
      file_name = ['rt_IT_2_sz_' int2str(sample_size(l)) '_NonZ_nonwin_NoSys_1-100_MonC_100_p-index_0'];
      file_data = load([file_name '.mat'], 'EstSys');
      EstSys_op = file_data.EstSys;
      
    for m = 1:length(alpha)
        fprintf('  Processing alpha %.1f (%d/%d)\n', alpha(m), m, length(alpha));
        
        % 一次性加载文件，避免重复加载
        file_name = ['rt_IT_2_sz_' int2str(sample_size(l)) '_NonZ_nonwin_NoSys_1-100_MonC_100_p-index_' num2str(alpha(m))];
        file_data = load([file_name '.mat'], 'EstSys', 'Hp');
        EstSys = file_data.EstSys;
        Hp = file_data.Hp;
        
        % 预计算Expect_hp和P矩阵（如果对所有j都相同）
        
        
        for j = 1:100  % test system
            theta_true = Theta_true(:,j);
            sigma = sigma_true(2,j);
            % 预计算当前j的P矩阵
            c = mean(exp(Hp(1,:,j)));
            P = eye(np);
%             dr = 0.9;
%             t = abs(dr).^(1:np);
%             triuP = triu(repmat(t, np, 1), 1);
%             P = triuP + triuP' + diag(t);
            P = c*P;
                      if cond(P) > 1e+100
                cond_flag = 0;
            end

            try
                 P_chol = chol(P)';
                           catch
                 chol_flag = 0;
                 P_chol = chol(P+1e-4*eye(np))';
           
            end
            
            % 预分配Phi矩阵
            Phi = zeros(sample_size(l) - np, np);
            
            
            for i = 1:100  % Monte Carlo simulation

                
                Esy = EstSys{1,j}{1,i};
                Esy_op = EstSys_op{1,j}{1,i};

                % 获取数据
                data = Data{2}{j}{i}(1:sample_size(l));
                yt = data.y;
                u = data.u;
                N = length(u);
                ns = N - np;
                y = yt(np+1:end);
                
                % 向量化构建Phi矩阵
                for k = 1:np
                    Phi(:,k) = u(end - ns - k + 1 : end - k);
                end
                
                Rt = triu(qr([Phi y]));
                try
                    Rt = Rt(1:np+1,:);
                catch
                    Rt = [Phi' y];
                end
                R1 = real(triu(qr([Rt(:,1:np)*P_chol Rt(:,np+1); sqrt(sigma)*eye(np) zeros(np,1)])));
                R = R1(1:np+1,:);
                R1 = R(1:np,1:np);
                R2 = R(1:np,np+1);

              

                               
                % 计算估计值
               Esy_expecthp = P_chol/R1*R2;

                % 计算误差
                error_op = Esy_op - theta_true;
                error1 = Esy_expecthp - theta_true;
                error2 = Esy - Esy_expecthp ;
                error =  Esy - theta_true;
                
                % 计算output prediction error  
                Phi_error_op = Phi*error_op;
                Phi_error1 = Phi * error1;
                Phi_error2 = Phi * error2;
                Phi_error = Phi * error;
                
		mseop(i,j) = norm(Phi_error_op)^2;
                mse1(i,j) = norm(Phi_error1)^2;
                mse2(i,j) = norm(Phi_error2)^2;
                msecorss(i,j) =2* Phi_error1' * Phi_error2;
                
                SMSEg(i,j) = sum(error(:).^2);
                SMSEy(i,j) = sum(Phi_error(:).^2);
            end
            
            % 存储每个系统的平均结果
	    eachmse_op(j) = mean(mseop(:,j));
            Eachmse1(m,j)= mean(mse1(:,j));
            eachmse2(m,j) = mean(mse2(:,j));
            eachmsecorss(m,j) = mean(msecorss(:,j));
            
            eachSMSEg(m,j) = mean(SMSEg(:,j));
            eachSMSEy(m,j) = mean(SMSEy(:,j));

        end

        % 计算总体平均
        MSEg(l,m) = mean(SMSEg(:));
        MSEy(l,m) = mean(SMSEy(:));
    end
    
      eachmse1 = Eachmse1 - eachmse_op;
      eachMSE = eachmse1 + eachmse2 + eachmsecorss;


    % 保存中间结果
    filename = sprintf('IT2_smse_%d', sample_size(l));
    save([filename '.mat'], 'MSEg', 'MSEy','eachSMSEg','eachSMSEy','eachmse1', 'eachmse2', 'eachmsecorss','eachMSE', 'eachmse_op');
end

fprintf('所有计算完成！\n');


