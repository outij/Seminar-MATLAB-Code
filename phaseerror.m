% --- Constants & Inputs ---
c = 3e8;                        % Speed of light (m/s)
f = linspace(0.9e9,1.1e9,100); %frequency vector of size 1x100
delta_f=f(2)-f(1);%frequency step size%
num_drones=24;
f_c=1e9;                %centre frequency
sigma_f=50e6;
term_sum=0;
E_init=0;%for a given frequency%
mu_0 = 4*pi*1e-7;
C0=sqrt((mu_0*3*1e8)/(4*pi));
b=(0.3/sqrt(2)); % side length of antenna constant in m 
P_total=1;%in watt%
x= -12.5+ 25.*rand(num_drones,1); %drones position distributed randomly i.e. ri calculation%
y= -2.5+ 5.*rand(num_drones,1);
z= 500 + 1.*rand(num_drones,1);
Delta_r =0.1; %position error   %normal position distribution of drones
[X,Y]=meshgrid([-99:1:100],[-99:1:100]);    
R=[0,0,0];%desired point
Delta_t = 0;  
M=100;% Timing jitter std dev (seconds)
for j=[1:M]
    pterm(j)=exp(-0.5*(((f(j)-f_c)/sigma_f)^2));
    term_sum=term_sum+pterm(j);
end
array_gain_sum = zeros(size(X));
for j=[1:M]
    k(j)=(2*pi*f(j))/c;   %k for each frequency step
    term(j) = exp(-0.5 * (((f(j) - f_c) / sigma_f)^2));
    p(j) = (P_total * term(j)) / (term_sum * delta_f);
    gain_term_sum = zeros(size(X));
    E_total = zeros(size(X));
    for i=[1:num_drones]
        %r-ri calculation
        d_x = (Y - x(i)).^2;
        d_y = (X - y(i)).^2;
        d_z = (0 - z(i)).^2;
        d_grid = sqrt(d_x + d_y + d_z); %100x100 matrix
        %R-ri calculation
        d_R_x = (-x(i) + R(1))^2;
        d_R_y = (-y(i) + R(2))^2;
        d_R_z = (-z(i) + R(3))^2;
        d_R_val = sqrt(d_R_x + d_R_y + d_R_z); %single value
        %calculation of means_phi<i,j>
        mean_phi= k(j) .* (d_grid - d_R_val); %100x100
        %calculation of standard deviation
        sigma= k(j)*sqrt(Delta_r^2);
        %calculation of phi_ij
        phi_ij = mean_phi + randn(size(mean_phi)) .* sigma; %100x100
        P_val = p(j) * delta_f;
        theta_grid = acos(d_z ./ d_grid);
        % Element gain over grid
        G_val = (((k(j)*b)^2)/pi) .* (((sin((k(j)*theta_grid*b)/2)) ./ ((k(j)*theta_grid*b)/2)).^2);
        % E-field superposition over grid i.e. at all grid points
        E_elem = (C0 .* (sqrt(G_val .* P_val)) .* cos(phi_ij)) ./ d_grid;
        E_total = E_total + E_elem;
        array_gain_term = P_val ./ (d_grid.^2);
        gain_term_sum = gain_term_sum + array_gain_term;
    end
    I_grid = (E_total.^2) / (4 * pi * 3 * 10);
    array_gain = (4 * pi * I_grid) ./ gain_term_sum;
    array_gain_sum = array_gain_sum + array_gain;
end
mean_array_gain=(array_gain_sum ./ M);
maximum_gain=max(mean_array_gain,[],'all');
disp(maximum_gain); % not in dB
mean_array_gain_dB = 10 * log10(abs(mean_array_gain));
surf(X, Y, mean_array_gain_dB, 'EdgeColor', 'none');
set(gca, 'YDir', 'reverse');
xlabel('x-position-m');
ylabel('y-position-m');
zlabel('Array gain (dB)');
xlim([-20 20]);
ylim([-20 20]);
title(sprintf('3D Surface Plot of Array Gain for positional error %.2f m.', Delta_r));
colormap jet;
colorbar;
view(3);