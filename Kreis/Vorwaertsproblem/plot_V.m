% Plot des berechneten Gravitationspotentials und der Berandung
% -------------------------------------------------------------------------------------------------

function plot_V(n,R,V,h,berandung,aktive_knoten,aktive_zellen,n_zellen)

  % Vorbereitungen
  figure;
  hold on;

  % Jede Zelle wird einzeln gepatcht
  for k = 1:n_zellen
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x = [-R+(i-1)*h -R+i*h -R+i*h -R+(i-1)*h];                                  % x-Koordinaten der Knoten
    y = [-R+(j-1)*h -R+(j-1)*h -R+j*h -R+j*h];                                  % y-Koordinaten der Knoten
    [dof1 dof2 dof3 dof4] = knotennummern_einer_zelle(i,j,aktive_knoten);       % Knotennummern unter den aktiven Knoten
    z = [V(dof1) V(dof2) V(dof3) V(dof4)];
    patch(x,y,z,z);
  endfor

  % Plot
  %shading interp; colormap("viridis"); colorbar;
  plot3(berandung(1,:),berandung(2,:),zeros(1,size(berandung,2)),"r-","LineWidth",1);

  % Beschriftungen
  xlabel("x","Fontsize",11), ylabel("y","Fontsize",11); zlabel("Gravitationspotential V","Fontsize",11);
  title("Numerische Berechnung des Gravitationspotentials V", "Fontsize", 13);
  legend("Gravitationspotential V", "Berandung");

endfunction
