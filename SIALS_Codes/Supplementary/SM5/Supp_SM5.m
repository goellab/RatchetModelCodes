%% Plot the two-params
ffile1=readmatrix("twoparamsa1f.dat");
a1=ffile1(:,1);f=ffile1(:,2);
xmin = 0.05;
xmax = 0.2;
ymin = 5;
ymax = 100;

figure; hold on
patch([a1; flipud(a1)], ...
      [f; ymin*ones(size(f))], ...
      [0.85 0.85 0.85], ...
      'EdgeColor','none')
patch([a1; flipud(a1)], ...
      [ymax*ones(size(f)); flipud(f)], ...
      'w', ...
      'EdgeColor','none')
plot(a1, f, "k", "LineWidth", 2)
text(0.11, 20, 'II',  'FontSize', 20, 'FontWeight','bold')
text(0.11, 70, 'I', 'FontSize', 20, 'FontWeight','bold')
xlabel("$\alpha_1$", "Interpreter", "latex")
ylabel("$f$", "Interpreter", "latex")
set(gca, "FontSize", 20)
xlim([xmin xmax])
ylim([ymin ymax])
box on
hold off



