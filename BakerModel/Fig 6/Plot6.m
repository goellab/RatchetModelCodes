data = load("Fig6a1.dat");
idx=t>=18 & t<=28;

t = data(:,1);
p = data(:,2);
a = data(:,3);
tau = data(:,4);
fb = data(:,5);
inh = data(:,6);
degP = data(:,7);
totalP= data(:,8);

% % Use Fig6a1.dat/Fig6b1.dat
plot(t(idx), fb(idx), 'k--', 'LineWidth', 1.5)
hold on
plot(t(idx), inh(idx), 'k-.', 'LineWidth', 1.5);
plot(t(idx), degP(idx), 'k:', 'LineWidth', 1.5);
plot(t(idx), totalP(idx), 'k', 'LineWidth', 1.5)
hold off
title("Spike at \alpha_2 = 8")
xline([20, 21.05, 22.2, 28],'--', {'Phase I', 'Phase II', 'Phase III', 'Phase IV'}, 'HandleVisibility', 'off', ...
    'LabelVerticalAlignment','top', 'LabelHorizontalAlignment', 'left');
lgd = legend("$j_{p \rightarrow p}$", "$j_{a \rightarrow p}$", "$j_{p \rightarrow \phi}$", 'Total Flux', 'Interpreter', 'latex');
fontsize(lgd, 15, 'points')


% % Use Fig6a2.dat/Fig6b2.dat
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
% ylim([-0.5 1.8])
