%% flares
t = linspace(0,120,4000);
peaks = [5 15 30 50 65 72 78 83 88 92 95 97 99 102 104 108 113 115 117];

y = zeros(size(t));
width = 1;    
amp = 10;       

for i = 1:length(peaks)
    a = peaks(i) - width/2;
    b = peaks(i);
    c = peaks(i) + width/2;
    y = y + amp * triangularPulse(a,b,c,t);
end

%% Increasing baseline after t = 102
m = 0.2; 
baseline = m*(t-102).*(t>=102);
y = y + baseline;

figure
set(gcf,'Position',[100 100 1200 300]) 
x1 = [0 55]; x2 = [60 120]; y1 = [13 13]; 
plot(t,y,'k','LineWidth',2); hold on;
plot(x1, y1, 'k--');
plot(x2, y1, 'k--');
hold off
text(25, 14, "PR", "FontSize",20)
text(90, 14, "PR \rightarrow RA", "FontSize",20)
xticks([])
yticks([])
xlabel('Time')
ylabel('Flares')
ylim([0 15])
set(gca,"FontSize",20)

%% memory variable
t = linspace(0,120,4000);
peaks = [30 78 92 95 97 99 102 104 108 115];
y = zeros(size(t));
amp = 3;  
for i = 1:length(peaks)
    y = y + amp * heaviside(t - peaks(i));
end

% figure
% set(gcf,'Position',[100 100 1200 300]) 
% plot(t,y,'k','LineWidth',2); hold on;
% for i=1:length(peaks)
%     xline(peaks(i), 'k--')
% end
% xlabel('Time')
% ylabel('Memory')
% ylim([0 12])
% xticks([])
% yticks([])
% set(gca, "FontSize", 20)