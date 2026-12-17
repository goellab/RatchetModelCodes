%% Plots the structurally stable flares, whose parameter combinations were chosen

import Bkr.*

P4 = [0.041641, 5.2893, 0.91114, 2.6006, 1.6234];
P1 = [0.048468, 5.9072, 0.75313, 3.0236, 1.5285];
P2 = [0.046942, 5.9573, 0.89222, 2.7743, 1.6965];
P3 = [0.038165, 5.4055, 0.98995, 3.1267, 1.5968];

[t1, y1] = Bkr(P1);
[t2, y2] = Bkr(P2);
[t3, y3] = Bkr(P3);
[t4, y4] = Bkr(P4);
t1 = t1 / (0.19*24);
t2 = t2 / (0.19*24);
t3 = t3 / (0.19*24);
t4 = t4 / (0.19*24);
figure;
plot(t1, y1(:, 1), 'b-', 'LineWidth', 2, 'DisplayName', '$\le$24h');
hold on;
plot(t2, y2(:, 1), 'k-', 'LineWidth', 2, 'DisplayName', '24-48h');
plot(t3, y3(:, 1), 'g-', 'LineWidth', 2, 'DisplayName', '48-72h');
plot(t4, y4(:, 1), 'r-', 'LineWidth', 2, 'DisplayName', '$\ge$72h');

xlabel('Time (days)', 'Interpreter', 'latex');
ylabel('$p$', 'Interpreter', 'latex');

legend('Location', 'best', 'Interpreter', 'latex');
set(gca, 'FontSize', 20);
xlim([6,12])
