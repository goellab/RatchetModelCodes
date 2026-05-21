%% The nullcline figure corresponding to $\alpha4$ and f

clear all
clc;

a2 = 8; a3 = 0.5; g = 1.25; 
a1=0.05;
ig = [0.07, 0.07];
ls = {'-', '-.', ':'};  
p_vals = linspace(0, 4, 2000); 
a_vals = linspace(0, 4, 2000);
[p_grid, a_grid] = meshgrid(p_vals, a_vals);

displayNames = { ...
    '\alpha_4 --, f --', ...
    '\alpha_4 \uparrow, f --', ...
    '\alpha_4 \uparrow, f \downarrow' ...
};

hold on

A4 = 3.5; F = 5;
dpdt = @(p, a) -g*p+a1./(1+F*a.^2)+(a2*p.^2./(1+p.^2))./(1+a.^2);
dadt = @(p, a) -a+A4*p.^2./(a3^2+p.^2);
dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);
[r1, r2] = ode_roots(ig, [a1, a2, a3, A4, g, F]);
plot(r1, r2, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'k', "HandleVisibility","off");
contour(p_grid, a_grid, dadt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
    'LineStyle', ls{1}, 'DisplayName', displayNames{1});
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
    'LineStyle', ls{1}, 'HandleVisibility',"off");


% A4 = 4.5; F = 5;
A4 = 5; F = 5;
dpdt = @(p, a) -g*p+a1./(1+F*a.^2)+(a2*p.^2./(1+p.^2))./(1+a.^2);
dadt = @(p, a) -a+A4*p.^2./(a3^2+p.^2);
dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);
[r1, r2] = ode_roots(ig, [a1, a2, a3, A4, g, F]);
plot(r1, r2, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'k', "HandleVisibility","off");
contour(p_grid, a_grid, dadt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
    'LineStyle', ls{2}, 'DisplayName', displayNames{2});
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
    'LineStyle', ls{2}, 'HandleVisibility',"off");

A4 = 5; F = 2;
dpdt = @(p, a) -g*p+a1./(1+F*a.^2)+(a2*p.^2./(1+p.^2))./(1+a.^2);
dadt = @(p, a) -a+A4*p.^2./(a3^2+p.^2);
dpdt_vals = dpdt(p_grid, a_grid);
dadt_vals = dadt(p_grid, a_grid);
[r1, r2] = ode_roots(ig, [a1, a2, a3, A4, g, F]);
plot(r1, r2, 'ko', 'LineWidth', 2.0, 'MarkerSize', 7, ...
    'MarkerFaceColor', 'k', "HandleVisibility","off");
contour(p_grid, a_grid, dpdt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
    'LineStyle', ls{3}, 'DisplayName', displayNames{3});

hold off
legend('show');
xlabel("$p$", "Interpreter", "latex", "FontSize", 20)
ylabel("$a$", "Interpreter", "latex", "FontSize", 20)
% axis([0 0.2 0 0.5])
axis([0.04 0.14 0 0.25])
set(gca, "FontSize", 20)
legend("Location", "southeast", "FontSize", 15);
box on;
% x2=[0.43,0.4];y2=[0.19,0.23];annotation("arrow", x2, y2, "Color","black");
% x3=[0.43,0.46];y3=[0.41,0.44];annotation("arrow", x3, y3, "Color","black");

text(0.0685, 0.12, 'III', 'Interpreter','latex', 'FontSize', 15)
text(0.07, 0.04, 'I', 'Interpreter','latex', 'FontSize', 15)
text(0.055, 0.075, 'II', 'Interpreter','latex', 'FontSize', 15)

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


% contour(p_grid, a_grid, dadt_vals, [0, 0], 'k', 'LineWidth', 2.0, ...
%     'LineStyle', ls{3}, 'DisplayName', '\alpha_4 \uparrow, f \downarrow');
