beep off
clear

a4data = readmatrix("a4Plot.dat");
t=a4data(:,1);
p=a4data(:,2);
a4d=a4data(:,4);


ploc = readmatrix("ploc.dat");
t2=ploc(:,1); p2=ploc(:,2); 
pdash=ploc(:,5);

figure(1);
plot(t2/(0.19*24), p2, "k--", "LineWidth", 2)
hold on
plot(t2/(0.19*24), pdash, "k:", "LineWidth", 2)
plot(t/(0.19*24), p, "k", "LineWidth", 2)
hold off
xlabel("time (days)")
ylabel('$\mathrm{Information\ in\ } p$', 'Interpreter','latex');
ylim([-0.45 0.55])
set(gca, "FontSize", 20)
lg = legend("$p(t)$", "$\dot{p}$", "$\alpha_4 \rightarrow p(t)$");
lg.Interpreter='latex';
lg.Location='southwest';
lg.FontSize=16;
lg.EdgeColor='None';
xline(8.57, 'k-.', "HandleVisibility", "off"); 
xlim([6 15])

figure(2);
plot(t/(0.19*24), a4d, "k", "LineWidth", 2)
xlabel("time (days)")
ylabel("$\alpha_4$", "Interpreter", "latex")
xlim([6 15])
set(gca, "FontSize", 20)