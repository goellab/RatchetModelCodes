data = load("two_bifurcation.dat");
idx1 = find(data(:,2) == 0.025);
data(idx1, :) = [];
a2=data(:,1);a1=data(:,2);
poneptwo=csvread("twoParams_final.csv");
a11=poneptwo(:,1);
a21=poneptwo(:,2);
[in, out]=inpolygon(a11, a21, a1, a2);

x_min = 0; x_max = 20;
y_min = 0.02; y_max = 0.12;
[x_grid, y_grid] = meshgrid(linspace(x_min, x_max, 200), linspace(y_min, y_max, 200));
points_grid = [x_grid(:), y_grid(:)];
in2 = inpolygon(points_grid(:,1), points_grid(:,2), a2, a1);
outside_points = points_grid(~in2, :);
outside_points = datasample(outside_points, 100000);
k = convhull(outside_points(:,1), outside_points(:,2));

fill(outside_points(k,1), outside_points(k,2), [0.85, 0.85, 0.85], 'EdgeColor', 'none');
hold on;
fill(a2, a1, 'w', 'EdgeColor', 'k', 'LineWidth', 1.5);
plot(a21(in),a11(in),'ko','MarkerSize', 1, 'MarkerFaceColor', 'k')
plot(a2, a1, 'k-', 'LineWidth', 1.5);
plot(8,0.025,'ko', 'MarkerSize',10, 'MarkerFaceColor','k')
plot(9.5,0.025,'^', 'MarkerSize',10, 'MarkerFaceColor','k')
plot(8,0.1,'-s', 'MarkerSize', 10, 'MarkerFaceColor','k')
hold off
text(10,0.03,"B", "FontSize",30)
text(12,0.07,"M", "FontSize",30)
f = gca;
f.FontSize = 20;
xlabel('\alpha_2', 'Interpreter', 'tex')
ylabel('\alpha_1', 'Interpreter', 'tex')

ylim([0.025 0.1])
xlim([0 20])
yticks([0.025 0.0625 0.1])
xticks([0 10 20])


