% Plotten der Dichte als genäherte Lösung des inversen Problems
% -------------------------------------------------------------------------------------------------
function plotDichte(R,h,rho_approx,aktive_zellen,n_zellen)

  % Vorbereitungen
  %figure;
  hold on;

  % Jede Zelle einzeln gepatcht
  for k = 1:n_zellen
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x = [-R+(i-1)*h -R+i*h -R+i*h -R+(i-1)*h];                                  % x-Koordinaten der Knoten
    y = [-R+(j-1)*h -R+(j-1)*h -R+j*h -R+j*h];                                  % y-Koordinaten der Knoten
    patch(x,y,rho_approx(k));                                                   % rho_approx gibt Farbe an
  endfor

  % Einstellungen für den Plot
  %shading interp; colormap("viridis");
  colorbar;

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11);
  title("Approximation an die gesuchte Dichte", "Fontsize", 13);
  legend("Dichte");

endfunction
