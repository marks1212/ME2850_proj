function [Itrap] = Trapezoid(a,b,n)
%variables
h=(b-a)/(n-1);
ti=a:h:b;
fi=TorqueModel(ti);

Itrap=(h/2)*(fi(1)+fi(n)+2*sum(fi(2:1:n-1)));
end