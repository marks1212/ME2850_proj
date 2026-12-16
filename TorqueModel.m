function [f] = TorqueModel(theta)
u = theta./0.120;
f=2.154.*u+(0.4999.*sinh(2.9998.*u));
end