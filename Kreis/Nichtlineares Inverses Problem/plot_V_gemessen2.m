% Plot des gemessenen Gravitationspotentials
% -------------------------------------------------------------------------------------------------

function plot_V_gemessen2(R,V_gemessen,h,aktive_knoten,satelliten)

  % Vorbereitungen
  n_satelliten = size(satelliten,1);
  %figure;
  hold on;
  x = zeros(n_satelliten,1); y = zeros(n_satelliten,1); z = zeros(n_satelliten,1);

  for l = 1:n_satelliten
    k = satelliten(l);                                                          % Knotennummer unter den aktiven Knoten
    i = aktive_knoten(k,1); j = aktive_knoten(k,2);                             % i und j-Werte für den aktuellen Satellitenknoten
    x(l) = -R+(i-1)*h; y(l) = -R+(j-1)*h;                                       % Koordinaten
    z(l) = V_gemessen(l);                                                       % V_gemessen hat Laufindex über Satelliten, daher l statt k
  endfor

  % Plot
  scatter3(x,y,z,"b-","LineWidth",1);                                           % 3D-Punktplot
  %shading interp; colormap("viridis"); colorbar;

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11); zlabel("Gravitationspotential V","Fontsize",11);
  title("Mittels Satelliten gemessene Gravitationsdaten", "Fontsize", 13);
  legend("Gravitationspotential V");

endfunction
