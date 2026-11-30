file1 = readmatrix("f3m_fmin2.dat");
file2 = readmatrix("f1m_fmin2.dat");
file3 = readmatrix("f15d_fmin2.dat");
% file1 = readmatrix("f3m_fmin1.dat");
% file2 = readmatrix("f1m_fmin1.dat");
% file3 = readmatrix("f15d_fmin1.dat");
% file1 = readmatrix("f3m_fmin0.1.dat");
% file2 = readmatrix("f1m_fmin0.1.dat");
% file3 = readmatrix("f15d_fmin0.1.dat");

t = file3(:,1)/(0.19*24*30);
fmin=2;


f1 = file1(1:length(t),5);
f2 = file2(1:length(t),5);
f3 = file3(:,5);

h1 = plot(t,f1,"k:",'LineWidth',2,'DisplayName','3 months');
hold on
h2 = plot(t,f2,"k--",'LineWidth',2,'DisplayName', '1 month');
h3 = plot(t,f3,"k-.",'LineWidth',2, 'DisplayName','15 days');
hold off
lgd=legend([h1, h2, h3], 'FontSize', 15, 'Location', 'northeast');
lgd.AutoUpdate='off';
yline(fmin, 'k--')
xlim([0 10])
ylim([-0.025 5])
xlabel("time (months)")
ylabel("Dynamics of $f$", "Interpreter", "latex")
% text(3,4.7,sprintf('$f_{min}=%.1f$', fmin),"Interpreter","latex",'FontSize',20)
text(3,1,sprintf('$f_{min}=%.1f$', fmin),"Interpreter","latex",'FontSize',20)
set(gca,'FontSize',20)