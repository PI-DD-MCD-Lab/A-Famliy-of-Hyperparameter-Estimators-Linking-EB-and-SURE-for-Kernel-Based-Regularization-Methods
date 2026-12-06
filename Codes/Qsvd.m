function Q_alpha = Qsvd(Q,alpha)
[U,S,V]=svd(Q);
n = size(S);
X=zeros(n);
for i=1:n
    X(i,i)=S(i,i).^alpha;
end
Q_alpha =U*X*V';
end


