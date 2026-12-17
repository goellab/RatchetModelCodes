%% Plots the parallel coordinate plots for all time-duration of flares

inputfile = "lhs_50000BiFW.csv";
raw_data = readmatrix(inputfile); 

params = raw_data(:,1:5);  
spike_widths = raw_data(:,6);  

scale_factors = [100, 1, 10, 1, 10];
param_names = {'\alpha_1','\alpha_2','\alpha_3','\alpha_4','\gamma'};

params_scaled = params .* scale_factors;

labels = strings(size(spike_widths));
labels(spike_widths < 24) = "<24h";
labels(spike_widths >=24 & spike_widths <48) = "24-48h";
labels(spike_widths >=48 & spike_widths <72) = "48-72h";
labels(spike_widths >=72) = ">72h";


P1 = [0.048468, 5.9072, 0.75313, 3.0236, 1.5285].*scale_factors;
P2 = [0.046942, 5.9573, 0.89222, 2.7743, 1.6965].*scale_factors;
P3 = [0.038165, 5.4055, 0.98995, 3.1267, 1.5968].*scale_factors;
P4 = [0.041641, 5.2893, 0.91114, 2.6006, 1.6234].*scale_factors;

P_baselines = {P1, P2, P3, P4};
all_possible_labels = ["<24h","24-48h","48-72h",">72h"];

[~, sort_idx] = sort(spike_widths,'descend');
params_sorted = params_scaled(sort_idx,:);
labels_sorted = labels(sort_idx);

x = 1:length(param_names);
dark_gray = [0.4 0.4 0.4];


for i = 1:length(all_possible_labels)
    current_label = all_possible_labels(i);
    idx = labels_sorted == current_label;

    figure; hold on;

    if any(idx)
        for j = find(idx)'
            plot(x, params_sorted(j,:), '-', 'Color', dark_gray, ...
                'LineWidth', 1, 'HandleVisibility','off');
        end
    end

    plot(x, P_baselines{i}, '-ko', 'LineWidth', 2, ...
        'MarkerFaceColor', 'k', 'DisplayName', sprintf('%s baseline', current_label));
    xticks(x);
    xticklabels({'\alpha_1 (×10^{-2})', '\alpha_2 (×10^{0})', '\alpha_3 (×10^{-1})', '\alpha_4 (×10^{0})', '\gamma (×10^{-1})'});
    ylabel('Scaled parameter values');
    set(gca,'FontSize',20);
    legend('show','Location','northeast');
    box on;
    hold off;
end


