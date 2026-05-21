%% Plotting the nullclines with a closeup detail to visualise the Saddle node bifurcation
%% The values correspond to the RMS value of "f" at different flare-interval time

clear all;
format long;

a1=0.05; a2=8; a3=0.5; a4=3.5; g=1.25; 
ig2 = [0.09,0.12]; 
ig3  = [0.07,0.07];

F = {2.23, 1.88, 1.09};
LS = {':', '-.', '--'}; LW = {1.5,1.5,2}; MFC = {'k','k','w'};
C = {'ko', 'ko', 'w^'};
labels = ["f_{45d}=2.23", "f_{30d}=1.88", "f_{15d}=1.09"];

for f=1:length(F)

    dpdt = @(p, a) -g*p + a1./(1+F{f}*a.^2) + (a2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
    dadt = @(p, a) -a + a4 * p.^2 ./ (a3^2 + p.^2);
    
    p_vals = linspace(0, 8, 4000); 
    a_vals = linspace(0, 8, 4000);
    [p_grid, a_grid] = meshgrid(p_vals, a_vals);
    
    dpdt_vals = dpdt(p_grid, a_grid);
    dadt_vals = dadt(p_grid, a_grid);
    
    [pstar2, astar2] = ode_roots(ig2,F{f});
    [pstar3, astar3] = ode_roots(ig3,F{f});
    
    contour(p_grid, a_grid, dpdt_vals, [0, 0], 'LineColor', ...
        'k', 'LineWidth', LW{f}, 'LineStyle', LS(f), 'DisplayName', labels{f}); 
    
    hold on
    plot(pstar2, astar2, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'HandleVisibility', 'Off');
    plot(pstar3, astar3, C{f}, 'LineWidth', 2.0, 'MarkerSize', 7, 'MarkerFaceColor', MFC{f}, 'HandleVisibility', 'Off');

end
    
contour(p_grid, a_grid, dadt_vals, [0, 0], ...
    'LineColor', 'k','LineWidth',1.5, 'LineStyle', '-', 'HandleVisibility', 'Off'); 
hold off

x1 = [0.5 0.45];
y1 = [0.42 0.5];
annotation('textarrow', x1, y1, 'LineWidth', 1, 'LineStyle','-')

text(0.0675,0.055,"$\dot a$=0", "Interpreter","latex", "FontSize", 20)
text(0.095,0.1,"$\dot p$=0", "Interpreter","latex", "FontSize", 20)
text(0.08,0.125,"$\dot p$=0", "Interpreter","latex", "FontSize", 20)
legend("show", "FontSize", 15, "location", "best")
xlabel("$p$", "Interpreter", "latex","FontSize",50)
ylabel("$a$", "Interpreter", "latex","FontSize",50)
axis([0.05 0.12 0.05 0.14])



f=gca;
f.FontSize=20;


function [x1,x2] = ode_roots(ig, f)
    g=1.25; a1=0.05; a2=8; a3=0.5; a4=3.5; 

    function F = coupled_odes(x)
        F = zeros(2, 1);
        F(1) = -g*x(1) + a1/(1+f*x(2)^2)  + (a2*x(1)^2/(1+x(1)^2))/(1+x(2)^2); 
        F(2) = -x(2) + a4*x(1)^2/(a3^2+x(1)^2);
    end

    options = optimoptions('fsolve', 'Display', 'off', 'OptimalityTolerance', 1e-10, ...
        'OptimalityTolerance', 1e-10);
    [roots, ~, ~, ~] = fsolve(@coupled_odes, ig, options);
    x1 = roots(1); x2 = roots(2);
end



