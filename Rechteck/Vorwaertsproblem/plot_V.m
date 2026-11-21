% Plot des berechneten Gravitationspotentials und der Berandung
% -------------------------------------------------------------------------------------------------

function plot_V(n,Ix,Iy,V,berandung_func)

  % Vorbereitungen
  x = linspace(0,Ix,n); y = linspace(0,Iy,n); [xx, yy] = meshgrid(x,y);
  z = reshape(V,n,n)';                                                          % Transponieren hier wichtig, sonst gedreht

  % Plot
  surf(xx,yy,z); hold on;
  %shading interp; colormap("viridis"); colorbar;
  plot3(x,berandung_func(x),zeros(1,n),"r-","LineWidth",1);

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11); zlabel("Gravitationspotential V","Fontsize",11);
  title("Numerische Berechnung des Gravitationspotentials V", "Fontsize", 13);
  legend("Gravitationspotential V", "Berandung");

endfunction
