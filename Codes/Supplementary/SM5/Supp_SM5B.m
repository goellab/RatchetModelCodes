
fname  = 'diagram_af.dat';      
ylims  = [0 1];                 
D   = load(fname);
f   = D(:,1);
y   = D(:,2);                  
typ = D(:,4);
stable = (typ == 1);

step = hypot(diff(f)/range(f), diff(y)/range(y));
join = step < 0.05;

newRun = [true; ~join | (stable(2:end) ~= stable(1:end-1))];
runID  = cumsum(newRun);

figure; hold on
for r = 1:max(runID)
    idx = find(runID == r);
    if numel(idx) < 2, continue, end
    if stable(idx(1))
        plot(f(idx), y(idx), 'k-',  'LineWidth', 2)
    else
        plot(f(idx), y(idx), 'k--', 'LineWidth', 1.5)
    end
end
k = find(join & diff(stable) ~= 0);
plot(1.1622, 0.0936, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', ...
     'MarkerSize', 9, 'LineWidth', 1.5)

xlabel('$f$', 'Interpreter', 'latex', "FontSize", 20); 
ylabel('$a^*$', 'Interpreter', 'latex', "FontSize", 20)
xlim([1 5]); ylim(ylims); 
set(gca, 'FontSize', 20); box on
