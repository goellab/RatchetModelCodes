tau = 0.19;
[tspan, y] = Bkr_palindrome(7);
tspan = tspan/(tau*24);
figure;
plot(tspan, y(:,1), 'Color', 'k', 'LineWidth', 2)


f=gca;
f.FontSize = 20; 
ylabel("$p$", "Interpreter","latex")
xlabel("time (days)")
yticks([0 1 2])
xticks([0 12 24])
xlim([0 24])


function [tspan, y] = Bkr_palindrome(alpha4)
    
    alpha1 = 0.025; alpha3 = 0.5; gamma = 1.25; 
    alpha2min = 1; 
    alpha2max = 50; 
    alpha2T = 20; 

    p0 = 1e-3;
    a0 = 1e-3;
    A0 = 1;
    tspan = linspace(0, 100, 1000);

    y0 = [p0; a0; A0];
  
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    function dydt = Bode(t, y)
        p = y(1);
        a = y(2);
        A = y(3);

        dpdt = -gamma*p + (alpha1 + A*p^2./(1 + p^2))./(1 + a^2);
        dadt = -a + alpha4*p^2./(alpha3^2 + p^2);
        dAdt = (2*t*(alpha2max-alpha2min)*alpha2T^2)/((alpha2T^2 + t^2)^2);
        
        dydt = [dpdt; dadt; dAdt];
    end
    [tspan, y] = ode45(@Bode, tspan, y0, options);
end





