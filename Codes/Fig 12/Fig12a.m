%% Plotting the RMS vs flare-interval data, using the saved .dat files
format long;
files = {'f8m.dat','f6m.dat','f3m.dat','f45d.dat','f30d.dat','f15d2.dat'};
labels = {'8m', '6m', '3m', '45d', '30d', '15d'};
rms_vals = zeros(1, length(files));
for i = 1:length(files)
    d = readmatrix(files{i});

    t = d(:,1);    
    f = d(:,5);   

    valid = ~isnan(t) & ~isnan(f);
    t = t(valid);
    f = f(valid);

    start_idx = floor(0.5 * length(t));
    t = t(start_idx:end);
    f = f(start_idx:end);
    if length(t) < 2
        warning('File %s does not have enough data after trimming.', files{i});
        rms_vals(i) = NaN;
        continue;
    end

    dt = diff(t);         
    f_mid = f(1:end-1);   
    T = sum(dt);         

    rms_vals(i) = sqrt(sum((f_mid.^2).*dt) / T);
end

x = 1:length(labels);
figure;
plot(x(1:5), rms_vals(1:5), 'k-o', ...
     'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'k');
hold on;
plot(x(5:6), rms_vals(5:6), 'k--o', ...
     'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'k');
set(gca, 'XTick', x, 'XTickLabel', labels);
xlabel('Inter-flare interval');
ylabel('$f_{RMS}$', 'Interpreter', 'latex');
set(gca, 'FontSize', 20);
