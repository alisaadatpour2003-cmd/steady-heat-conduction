% Computer exercise 2 | Two-dimensional steady heat conduction
clearvars
clc
close all

% Rows follow y from bottom to top. Columns follow x from left to right.
Lx = 3; Ly = 2;
nx = 61; ny = 41;
x = linspace(0, Lx, nx);
y = linspace(0, Ly, ny);
dx = x(2) - x(1); dy = y(2) - y(1);
wx = 1/dx^2; wy = 1/dy^2;
den = 2*(wx + wy);

% Start with zero at the interior nodes and set the four edges once.
T = zeros(ny, nx);
T(1,:) = 0;
T(end,:) = 1 + sin(pi*x/Lx);
T(:,1) = y(:)/2;
T(:,end) = y(:)/2;

tol = 1e-15;
maxIter = 10000;
k = 0;
stepError = Inf;
stepHistory = zeros(maxIter, 1);
probeRows = [11, 21, 31];        % y = 0.5, 1.0 and 1.5 m
probeCol = 31;                   % x = 1.5 m
probeHistory = zeros(maxIter + 1, numel(probeRows));
probeHistory(1,:) = T(probeRows,probeCol).';

while stepError > tol && k < maxIter
    stepError = 0;
    for j = 2:ny-1
        for i = 2:nx-1
            oldValue = T(j,i);
            % The left and lower neighbors have already been updated.
            T(j,i) = (wx*(T(j,i-1) + T(j,i+1)) + ...
                      wy*(T(j-1,i) + T(j+1,i)))/den;
            stepError = max(stepError, abs(T(j,i) - oldValue));
        end
    end
    k = k + 1;
    stepHistory(k) = stepError;
    probeHistory(k+1,:) = T(probeRows,probeCol).';
end
stepHistory = stepHistory(1:k);
probeHistory = probeHistory(1:k+1,:);
converged = stepError <= tol;
if ~converged
    warning('Stopped at the iteration limit before satisfying tolerance.')
end

% The sine term gives the analytical correction to T = y/2.
[X,Y] = meshgrid(x,y);
Tanalytic = Y/2 + sin(pi*X/Lx).*sinh(pi*Y/Lx)/sinh(pi*Ly/Lx);
absError = abs(T - Tanalytic);
[maxExactError, peak] = max(absError(:));

fprintf('Grid: %d x %d nodes | dx = %.2f m | dy = %.2f m\n', ...
    nx, ny, dx, dy);
fprintf('Converged: %d | iterations: %d\n', converged, k);
fprintf('Tolerance: %.1e | final max change: %.16e\n', tol, stepError);
fprintf('Max absolute error: %.8e at (x,y) = (%.2f, %.2f) m\n', ...
    maxExactError, X(peak), Y(peak));
fprintf('\n y (m)    T numerical      T analytical     Absolute error\n');
for j = probeRows
    fprintf(' %4.2f     %.9f      %.9f      %.5e\n', ...
        y(j), T(j,probeCol), Tanalytic(j,probeCol), absError(j,probeCol));
end

figure('Name','Temperature field','Color','w')
[C,h] = contour(X,Y,T,0.2:0.2:1.8,'LineColor','k','LineWidth',1.15);
clabel(C,h,'LabelSpacing',245,'Color','k')
hold on
plot(x(probeCol)*ones(size(probeRows)),y(probeRows),'ko','MarkerFaceColor','w')
xlabel('x (m)'), ylabel('y (m)')
axis equal tight
box on

figure('Name','Temperature history','Color','w')
plot(0:k,probeHistory(:,1),'k-','LineWidth',1.4)
hold on
plot(0:k,probeHistory(:,2),'k--','LineWidth',1.4)
plot(0:k,probeHistory(:,3),'k-.','LineWidth',1.4)
xlabel('Iteration'), ylabel('Temperature at x = 1.5 m')
xlim([0 k])
legend('y = 0.5 m','y = 1.0 m','y = 1.5 m','Location','southeast')
grid on

figure('Name','Iteration error','Color','w')
semilogy(1:k,stepHistory,'k-','LineWidth',1.4)
hold on
yline(tol,'k--','Tolerance','LabelHorizontalAlignment','left')
if stepError > 0
    semilogy(k,stepError,'ko','MarkerFaceColor','w')
end
xlabel('Iteration'), ylabel('Maximum update')
ylim([tol/4 1])
grid on

figure('Name','Error against analytical solution','Color','w')
[C,h] = contour(X,Y,1e4*absError,0.1:0.1:0.6, ...
    'LineColor','k','LineWidth',1.15);
clabel(C,h,'LabelSpacing',245,'Color','k')
hold on
plot(X(peak),Y(peak),'ko','MarkerFaceColor','w')
xlabel('x (m)'), ylabel('y (m)')
title('Absolute error (contour values in units of 10^{-4})')
axis equal tight
box on
