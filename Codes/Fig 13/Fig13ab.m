file1 = readmatrix("f15days_symm_fmin2.dat");
file2 = readmatrix("f15days_asymm_fmin2.dat");
% file1 = readmatrix("f15days_asymm_fmin0.1.dat");
% file2 = readmatrix("f15days_symm_fmin0.1.dat");

t = file1(:,1)/(0.19*24*30);
fmin=0.1;
f1 = file1(1:length(t),2);
f2 = file2(1:length(t),2);

h1 = plot(t, f1, "k:", 'LineWidth', 2, ...
    'DisplayName', 'Flare II');

hold on

h2 = plot(t, f2, "k", 'LineWidth', 2, ...
    'DisplayName', 'Flare I');

hold off

lgd = legend([h1, h2], 'FontSize', 20, ...
    'Location', 'northwest', 'Interpreter', 'latex');
text(0.6,4.5,sprintf("$f_{min}$=%.1f",fmin), "Interpreter", "latex", "FontSize", 20)
text(0.3,0.03,"PR State", "FontSize", 18)
text(6,0.5,"RA State", "FontSize", 18)
text(8,0.03,"PR State", "FontSize", 18)
lgd.AutoUpdate = 'off';
ylim([0 0.75])
xlim([0 10.9])
xlabel("time (months)")
ylabel("$p$", "Interpreter", "latex")
set(gca, 'FontSize', 20)