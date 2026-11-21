% Plotten der Dichte als genäherte Lösung des inversen Problems
% Achtung: für nicht-quadratische Bereiche muss dieses Skript angepasst werden
% -------------------------------------------------------------------------------------------------

function plotDichte(Ix,Iy,rho_approx)

  % Vorbereitungen
  N = sqrt(size(rho_approx,1));
  n = N+1;

  % Plot
  rho_matrix = reshape(rho_approx,N,N)';                                        % Transponieren wichtig
  imagesc([0 Ix], [0 Iy], rho_matrix);

  % Anpassungen
  colorbar; colormap('jet');
  axis xy;                                                                      % Koordinatenursprung (0,0) unten links
  xlabel('x','Fontsize',11); ylabel('y','Fontsize',11);
  title("Mittels Thikonov berechnete Dichte rho",'Fontsize',13);

  % Linien zur Orientierung
  hold on;
  linien = linspace(0, 1, n);
  for i = 1:length(linien)
      line([linien(i), linien(i)], [0, Iy], 'Color', 'k', 'LineStyle', '-');    % Vertikal
      line([0, Ix], [linien(i), linien(i)], 'Color', 'k', 'LineStyle', '-');    % Horizontal
  endfor

endfunction
