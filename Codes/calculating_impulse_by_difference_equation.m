function impulse = calculating_impulse_by_difference_equation(Coefficients_of_AR,Coefficients_of_MA,n,m,numbers)
% Coefficients_of_AR = [A1 A2 ...Ap]
% Coefficients_of_MA = [B1 B2 ...Bq]
% n is the dimension of the output
% m is the dimension of the input
% numbers is the numbers of impulse responses
p = size(Coefficients_of_AR,2)/n;
q = size(Coefficients_of_MA,2)/m;
impulse = zeros(n,m*numbers);
for i = 1 : numbers
    H_temp = zeros(n*p,m);
    for j = 1 : p
        if i - j > 0
           H_temp(n*(j-1)+1:n*j,:) = impulse(:,m*(i-1-j)+1:m*(i-j));
        end
    end
        if i <= q            
           impulse(:,m*(i-1)+1:m*i) = Coefficients_of_MA(:,m*(i-1)+1:m*i) - Coefficients_of_AR*H_temp;
        else
            impulse(:,m*(i-1)+1:m*i) = - Coefficients_of_AR*H_temp;
        end    
end
    