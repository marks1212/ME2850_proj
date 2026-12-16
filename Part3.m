clc;clear;close all;

%%Variables

%Evaluate your selected torque model on the same uniform grids as Part 2. Use N = 10, 20, 40, 80,
%and 160 nodes.
a=0;
b=0.12;
n = [10 20 40 80 160];
h = (b-a)./(n-1);

%Implement the trapezoidal rule and composite Simpson's rule. Use the full set of nodes for both
%rules.

Itrap=zeros(size(n)); %make an empty vector for integral approx results
Isimp = zeros(size(n));

for i = 1:length(n) %use function of the torque model to calculate I for each method
    Itrap(i) = Trapezoid(a,b,n(i));
    Isimp(i) = Simpson(a,b,n(i));
end

%Integrate the selected model analytically over the same interval to obtain a reference. If you
%integrate using u, account for 𝑑𝜃 = 𝜃𝑑𝑢.
I=integral(@TorqueModel,a,b);

%Plot the energy and absolute error for both rules at each grid size. Plot both estimates versus N and
%mark the reference value
PctErrTrapezoid = abs(I-Itrap)/I*100;
PctErrSimpson = abs(I-Isimp)/I*100;

figure
plot(n,Itrap,'--o',n,Isimp,'s-')
yline(I,'r--','Analytical Solution');
xlabel('Number of nodes, N');
ylabel('Integrated torque');
legend('Trapezoidal Rule','Simpson''s Rule','Analytical Solution','Location','best');
grid on;


%On a log–log plot, compare the absolute error versus h for both rules. Estimate each observed
%order from the slope over the range where the errors follow a clear power law. State which points
%you used.

absErrTrapezoid = abs(I-Itrap);
absErrSimpson = abs(I-Isimp);
figure
loglog(h,absErrTrapezoid,'o-',h,absErrSimpson,'s-');
xlabel('Grid spacing, h');
ylabel('Absolute error');
legend('Trapezoidal Rule','Simpson''s Rule','Location','best');
grid on;

% Estimate convergence orders using the finest power-law region.
slopeTrap=(log(absErrTrapezoid(1))-log(absErrTrapezoid(end)))/(log(h(1))-log(h(end))); %slope for Trap method
slopeSimp=(log(absErrSimpson(1))-log(absErrSimpson(end)))/(log(h(1))-log(h(end))); %slope for Simpsons method


fprintf('The convergence order for the trapezoid rule is %f, and %f for Simpsons rule', slopeTrap, slopeSimp)