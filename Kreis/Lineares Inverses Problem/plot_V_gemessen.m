% Plot des gemessenen Gravitationspotentials und der Berandung
% -------------------------------------------------------------------------------------------------

function plot_V_gemessen(R,V_gemessen,h,berandung,aktive_knoten,satelliten)

  % Vorbereitungen
  n_satelliten = size(satelliten,1);
  %figure;
  hold on;
  x = zeros(n_satelliten,1); y = zeros(n_satelliten,1); z = zeros(n_satelliten,1);

  % Jeden Messpunkt einzeln anlegen
  for l = 1:n_satelliten
    k = satelliten(l);                                                          % Knotennummer unter den aktiven Knoten
    i = aktive_knoten(k,1); j = aktive_knoten(k,2);                             % i und j-Wert für aktuellen Satellitenknoten
    x(l) = -R+(i-1)*h; y(l) = -R+(j-1)*h;                                       % x- und y-Koordinaten
    z(l) = V_gemessen(l);                                                       % V_gemessen hat Laufindex über Satelliten, daher l statt k
  endfor

  % Plot
  scatter3(x,y,z,"b-","LineWidth",1);
  %shading interp; colormap("viridis"); colorbar;
  plot3(berandung(1,:),berandung(2,:),zeros(1,size(berandung,2)),"r-","LineWidth",1);

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11); zlabel("Gravitationspotential V","Fontsize",11);
  title("Gemessenes Gravitationspotential V", "Fontsize", 13);
  legend("Gravitationspotential V", "Berandung");

endfunction
