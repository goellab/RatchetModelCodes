data = load("Fig4.dat");
idx=t>=18 & t<=28;

t = data(:,1);
p = data(:,2);
a = data(:,3);
tau = data(:,4);
fb = data(:,5);
inh = data(:,6);
degP = data(:,7);
totalP= data(:,8);
pa = data(:, 9);
degA = data(:,10);
totalA = data(:,11);

plot(t(idx), p(idx), 'k', 'LineWidth', 1.5)
title("Spike at \alpha_1 = 0.3")
ylabel("[P]")
xlabel("time")
lgd=legend("P");
xline([20, 20.6, 21.5, 23.5, 24.6],'--', {'Phase I', 'Phase II', 'Phase III', 'Phase IV', 'Phase V'}, 'HandleVisibility', 'off', ...
    'LabelVerticalAlignment','top', 'LabelHorizontalAlignment', 'left');
ylim([0.2 1])


plot(t(idx), a(idx), 'k', 'LineWidth', 1.5)
title("Spike at \alpha_1 = 0.3")
xline([20, 20.5, 21.5, 23.5, 24.6],'--', {'Phase I', 'Phase II', 'Phase III', 'Phase IV', 'Phase V'}, 'HandleVisibility', 'off', ...
    'LabelVerticalAlignment','top', 'LabelHorizontalAlignment', 'left');
ylabel("[A]")
xlabel("time")
lgd=legend("A");
ylim([0 2.5])


plot(t(idx), fb(idx), 'k--', 'LineWidth', 1.5)
hold on
plot(t(idx), inh(idx), 'k-.', 'LineWidth', 1.5);
plot(t(idx), degP(idx), 'k:', 'LineWidth', 1.5);
plot(t(idx), totalP(idx), 'k', 'LineWidth', 1.5)
hold off
title("Spike at \alpha_1 = 0.3")
xline([20, 20.5, 21.5, 23.5, 24.6],'--', {'Phase I', 'Phase II', 'Phase III', 'Phase IV', 'Phase V'}, 'HandleVisibility', 'off', ...
    'LabelVerticalAlignment','top', 'LabelHorizontalAlignment', 'left');
lgd = legend("$j_{p \rightarrow p}$", "$j_{a \rightarrow p}$", "$j_{p \rightarrow \phi}$", 'Total Flux', 'Interpreter', 'latex');
fontsize(lgd, 15, 'points')
ylim([-0.5 1.8])


plot(t(idx), pa(idx), 'k--', 'LineWidth', 1.5)
hold on
plot(t(idx), degA(idx), 'k:', 'LineWidth', 1.5);
plot(t(idx), totalA(idx), 'k', 'LineWidth', 1.5)
hold off
title("Spike at \alpha_1 = 0.3")
xline([20, 20.5, 21.5, 23.5, 24.6],'--', {'Phase I', 'Phase II', 'Phase III', 'Phase IV', 'Phase V'}, 'HandleVisibility', 'off', ...
    'LabelVerticalAlignment','top', 'LabelHorizontalAlignment', 'left');
lgd = legend("$j_{p \rightarrow a}$", "$j_{a \rightarrow \phi}$", 'Total Flux', 'Interpreter', 'latex');
fontsize(lgd, 15, 'points')
ylim([-0.8 3.4])