function Fit = gof(theta_true, theta_est)
Fit = 100 .* (1-norm(theta_true-theta_est)./norm(theta_true-mean(theta_true)));
end

