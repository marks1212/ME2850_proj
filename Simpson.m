function [Isimp] = Simpson(a,b,n)
%variables
h=(b-a)/(n-1);
ti=a:h:b;
fi=TorqueModel(ti);

%Calculations
Isimp38= h*(3/8)*(fi(n-3)+3*fi(n-2)+3*fi(n-1)+fi(n));
Isimp13 = h/3*(fi(1)+fi(n-3)+4*sum(fi(2:2:n-4))+2*sum(fi(3:2:n-5)));
Isimp = Isimp13 + Isimp38;
end