scale_factors = [100, 1, 10, 1, 10];
param_names = {'\alpha_1','\alpha_2','\alpha_3','\alpha_4','\gamma'};

df = readmatrix("lhsFPfindFW.csv");

params = df(:,1:5) .* scale_factors;
time = df(:,6);


time_bins = [0, 24, 48, 72, Inf];
time_labels = {'<24h', '24-48h', '48-72h', '>=72h'};
nBins = 4;
nParams = 5;

time_group = discretize(time, time_bins);


mean_params = nan(nBins, nParams);

for k = 1:nBins
    idx = (time_group == k);

    for p = 1:nParams
        values = params(idx, p);
        values = values(isfinite(values));

        if ~isempty(values)
            mean_params(k,p) = mean(values);
        end
    end
end


mean_table = array2table(mean_params, ...
    'RowNames', time_labels, ...
    'VariableNames', param_names);

pointColor  = [0.75 0.75 0.75];
jitterWidth = 0.18;  

for p = 1:nParams
    figure;
    hold on;
    for k = 1:nBins
        values = params(time_group == k, p);
        values = values(isfinite(values));

        if isempty(values)
            continue;
        end

        nValues = numel(values);

        if nValues == 1
            xVals = k;
        else
            xVals = k + linspace(-jitterWidth, jitterWidth, nValues);
        end

        scatter(xVals, values, 18, 'filled', ...
            'MarkerFaceColor', pointColor, ...
            'MarkerEdgeColor', pointColor, ...
            'MarkerFaceAlpha', 0.7);
    end
    plot(1:nBins, mean_params(:, p), 'k--*', ...
        'LineWidth', 2, ...
        'MarkerSize', 10);

    xlim([0.5 nBins + 0.5]);
    xticks(1:nBins);
    xticklabels(time_labels);

    ylabel(sprintf('$%s \\times 10^{%d}$', ...
        param_names{p}, round(log10(scale_factors(p)))), ...
        'Interpreter', 'latex');

    set(gca, 'FontSize', 20);
    box on;
    hold off;
end
