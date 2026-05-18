%% Plot 1 year
ffile=readmatrix("f12m.dat");
t=ffile(:,1);p=ffile(:,2);a4=ffile(:,4);f=ffile(:,5);
t= t/(0.19*24*30*12);
figure;
plot(t, p,"k","LineWidth", 2)
xlabel("time (years)")
ylabel("$p$", "Interpreter", "latex")
text(1.1,0.25,"I", "FontSize", 20)
text(2.1,0.25,"I", "FontSize", 20)
text(3.1,0.25,"I", "FontSize", 20)
set(gca, "FontSize", 20)

figure;
plot(t, a4,"k","LineWidth", 2)
xlabel("time (years)")
ylabel("$\alpha_4$", "Interpreter", "latex")
set(gca, "FontSize", 20)

figure;
plot(t, f,"k","LineWidth", 2)
xlabel("time (years)")
ylabel("$f$", "Interpreter", "latex")
set(gca, "FontSize", 20)

%% Plot 3 months
ffile=readmatrix("f3m.dat");
t=ffile(:,1);p=ffile(:,2);a4=ffile(:,4);f=ffile(:,5);
t= t/(0.19*24*30*12);
figure;
plot(t, p,"k","LineWidth", 2)
hold on
plot([0.1, 0.62],[0.4 0.4],'k--')
plot([0.85, 1.4],[0.4 0.4],'k--')
plot([1.6, 2.14],[0.4 0.4],'k--')
hold off
ylim([0 1.2])
xlim([0 2.8])
text(0.37,0.465,"I", "FontSize", 20)
text(1.12,0.465,"I", "FontSize", 20)
text(1.87,0.465,"I", "FontSize", 20)
text(2.5,0.465,"I", "FontSize", 20)
text(0.77,0.75,"II", "FontSize", 20)
text(1.52,0.75,"II", "FontSize", 20)
text(2.27,0.75,"II", "FontSize", 20)
xlabel("time (years)")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20);

figure;
plot(t, a4,"k","LineWidth", 2)
xlabel("time (years)")
xline(0.75, 'k--')
xline(1.5, 'k--')
xline(2.25, 'k--')
ylabel("$\alpha_4$", "Interpreter", "latex")
xlim([0 2.8])
set(gca, "FontSize", 20)

figure;
plot(t, f,"k","LineWidth", 2)
xlabel("time (years)")
xline(0.75, 'k--')
xline(1.5, 'k--')
xline(2.25, 'k--')
ylabel("$f$", "Interpreter", "latex")
xlim([0 2.8])
set(gca, "FontSize", 20)



%% Plot 15days
ffile=readmatrix("f15d.dat");
t=ffile(:,1);p=ffile(:,2);a4=ffile(:,4);f=ffile(:,5);
t= t/(0.19*24*30);
figure;
plot(t, p,"k","LineWidth", 2)
hold on
plot([0.45, 1.8],[0.45 0.45],'k--')
plot([2.25, 2.85],[0.45 0.45],'k--')
plot([3.33, 4.33],[0.45 0.45],'k--')
plot([5, 6],[0.45 0.45],'k--')
hold off
text(1.2,0.55,"I", "FontSize", 20)
text(2.48,0.55,"I", "FontSize", 20)
text(3.8,0.55,"I", "FontSize", 20)
text(5.51,0.55,"I", "FontSize", 20)
text(2.1,0.75,"II", "FontSize", 20)
text(3.1,0.75,"II", "FontSize", 20)
text(4.6,0.75,"II", "FontSize", 20)
text(7.41,0.75,"II", "FontSize", 20)
text(0.20,0.12,"PR","FontSize", 20)
text(6.25,0.35,"RA","FontSize", 20)
yline(0.07, 'k:')
yline(0.2975, 'k:')
xlim([0 10])
xlabel("time (months)")
ylabel("$p$", "Interpreter", "latex")
set(gca, "FontSize", 20)

figure;
plot(t, a4,"k","LineWidth", 2)
xlabel("time (months)")
xline(2.2, 'k--')
xline(3, 'k--')
xline(4.5, 'k--')
xline(7.4, 'k--')
xlim([0 10])
ylabel("$\alpha_4$", "Interpreter", "latex")
set(gca,"FontSize", 20)

figure;
plot(t, f,"k","LineWidth", 2)
xlabel("time (months)")
xlim([0 10])
xline(2.2, 'k--')
xline(3, 'k--')
xline(4.5, 'k--')
xline(7.4, 'k--')
ylabel("$f$", "Interpreter", "latex")
set(gca, "FontSize", 20)






