% Plot der gemessenen Gravitationsdaten
% Ausgangssituation des linearen inversen Gravimetrieproblems
% -------------------------------------------------------------------------------------------------

function plot_V_gemessen(V_gemessen,Ix,Iy,n,satelliten,berandung_func)

  % Vorbereitungen
  x = linspace(0,Ix,n); y = linspace(Iy-Iy/(n-1),Iy,2);                                    % Festlegen auf zwei Reihen
  [xx, yy] = meshgrid(x,y);
  z = reshape(V_gemessen,n,2)';                                                            % Transponieren hier wichtig, sonst gedreht

  % Plot
  surf(xx,yy,z); hold on;
  axis([0 Ix 0 Iy]);
  %shading interp; colormap("viridis"); colorbar;
  plot3(x,berandung_func(x),zeros(1,n),"r-","LineWidth",1);

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11); zlabel("Gravitationspotential V","Fontsize",11);
  title("Gemessenes Gravitationspotential V", "Fontsize", 13);
  legend("Gravitationspotential V", "Berandung");

endfunction
