D   = load('diagram_pf.dat');
f   = D(:,1);  
p = D(:,2);
cyt = p;
typ = D(:,4);
step = hypot(diff(f)/range(f), diff(cyt)/range(cyt));
join = step < 0.05;              

stable = (typ == 1);
newRun = [true; ~join | (stable(2:end) ~= stable(1:end-1))];
runID  = cumsum(newRun);

figure; hold on
for r = 1:max(runID)
    idx = find(runID == r);
    if numel(idx) < 2, continue, end
    if stable(idx(1))
        plot(f(idx), cyt(idx), 'k-',  'LineWidth', 2)
    else
        plot(f(idx), cyt(idx), 'k--', 'LineWidth', 1.5)
    end
end

k = find(join & diff(stable) ~= 0);
plot(1.1622, 0.0829, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', ...
     'MarkerSize', 9, 'LineWidth', 1.5)

xlabel('$f$', 'Interpreter', 'latex');
ylabel('$p^*$', 'Interpreter', 'latex')
xlim([1 5]); ylim([0 0.35]); set(gca, 'FontSize', 20); box on