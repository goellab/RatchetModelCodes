%% Plot the relative closeness of the parameters of <24h, 24-48h, 48-72h with the base params, i.e., >72h.

base_params = [0.041, 5.289, 0.911, 2.6, 1.623];
closest_params3 = [0.038, 5.405, 0.989, 3.126, 1.596];
closest_params2 = [0.047, 5.957, 0.892, 2.774, 1.696];
closest_params1= [0.048, 5.907, 0.753, 3.023, 1.528];


diffs_3=((closest_params3-base_params)./base_params) * 100;
diffs_2=((closest_params2-base_params)./base_params) * 100;
diffs_1=((closest_params1-base_params)./base_params)* 100;


param_names = {'\alpha_1','\alpha_2','\alpha_3','\alpha_4','\gamma'};

figure;


subplot(1,3,1);
stem(diffs_1,'filled','LineWidth',2,'Color','k'); 
xticks(1:5); xticklabels(param_names);
ylabel('Relative change (%)');
title('Closest in <24h');
ylim([-50 50]); % adjust range as needed
yline(0,'--k');
yticks([-50,-30,-10,0,10,30,50])
set(gca,"FontSize",20)
% Subplot 2: 24–48h
subplot(1,3,2);
stem(diffs_2,'filled','LineWidth',2,'Color','k');
xticks(1:5); xticklabels(param_names);
ylabel('Relative change (%)');
title('Closest in 24–48h');
ylim([-50 50]);
yticks([-50,-30,-10,0,10,30,50])
yline(0,'--k');
set(gca,"FontSize",20)
% Subplot 3: 48–72h
subplot(1,3,3);
stem(diffs_3,'filled','LineWidth',2,'Color','k');
xticks(1:5); xticklabels(param_names);
ylabel('Relative change (%)');
title('Closest in 48–72h');
ylim([-50 50]);
yticks([-50,-30,-10,0,10,30,50])
yline(0,'--k');
set(gca,"FontSize",20)


