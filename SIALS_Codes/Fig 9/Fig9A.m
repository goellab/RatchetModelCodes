%% The nullcline figure corresponding to changes in $\alpha_1$ and $f$

clear all
clc;

a2 = 8; a3 = 0.5; g = 1.25; 
a4 = 3.5;
ig = [0.001, 0.001];
A1 = [0.05, 0.052, 0.052]; 
F = [5, 5, 13];
ls = {'-.', ':', '--'}; fb = {'k', 'k', 'k'};
p_vals = linspace(0, 4, 2000); 
a_vals = linspace(0, 4, 2000);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);

displayNames = { ...
    '\alpha_1 --, f --', ...
    '\alpha_1 \uparrow, f --', ...
    '\alpha_1 \uparrow, f \uparrow' ...
};
hold on
for i = 1:length(A1)
    dpdt = @(p, a) -g * p + A1(i)./(1 + F(i) * a.^2) + (a2 * p.^2 ./ (1 + p.^2)) ./ (1 + a.^2);
    dadt = @(p, a) -a + a4*p.^2./(a3^2 + p.^2);
    dpdt_vals = dpdt(p_grid, a_grid);
    dadt_vals = dadt(p_grid, a_grid);
    [r1, r2] = ode_roots(ig, [A1(i), a2, a3, a4, g, F(i)]);
    plot(r1, r2, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, ...
        'MarkerFaceColor', fb{i}, "HandleVisibility","off");
    contour(p_grid, a_grid, dadt_vals, [0, 0], 'LineColor', 'k', 'LineWidth',2.0, "HandleVisibility","off");
    contour(p_grid, a_grid, dpdt_vals, [0, 0], 'LineColor', 'k', 'LineWidth',2.0, ...
        'LineStyle', ls{i}, 'DisplayName', displayNames{i});
end
hold off


legend('show');
xlabel("$p$", "Interpreter", "latex", "FontSize", 20)
ylabel("$a$", "Interpreter", "latex", "FontSize", 20)
axis([0.04 0.14 0 0.25])
box on;
set(gca, "FontSize", 20)
legend("Location", "southeast", "FontSize", 15);
text(0.07, 0.04, 'I', 'Interpreter','latex', 'FontSize', 15)
text(0.08, 0.12, 'II', 'Interpreter','latex', 'FontSize', 15)
text(0.055, 0.065, 'III', 'Interpreter','latex', 'FontSize', 15)

function [x,y] = ode_roots(ig, params)
    g = params(5); 
    a4 = params(4); 
    a3 = params(3); 
    a1 = params(1); 
    a2 = params(2);  
    f=params(6);
    function F = coupled_odes(x)
        F = zeros(2, 1);
        F(1)=-g*x(1)+a1/(1+f*x(2)^2)+(a2*x(1)^2/(1+x(1)^2))/(1+x(2)^2); 
        F(2)=-x(2)+a4*x(1)^2/(a3^2+x(1)^2);
    end
    options = optimoptions('fsolve', 'Display', 'off');
    [roots, ~, ~, ~] = fsolve(@coupled_odes, ig, options);
    x = roots(1); y = roots(2);
end


