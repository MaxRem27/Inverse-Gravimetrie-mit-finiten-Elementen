% Aufbauen der Systemmatrix A und der lokalen Elementmatrix E
% -------------------------------------------------------------------------------------------------

function [A_temp,E] = A_assembly(aktive_zellen,n_zellen,aktive_knoten,n_knoten)

  % Vorbereitungen
  A_temp = sparse(n_knoten,n_knoten);

  % lokale Elementmatrix, berechnet auf Referenzquadrat
  E = zeros(4);
  E = 1/6 * [ 4 -1 -2 -1;
             -1  4 -1 -2;
             -2 -1  4 -1;
             -1 -2 -1  4];

  % Assemblieren, Iteration über alle Zellen
  for k = 1:n_zellen
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    [lu ru ro lo] = knotennummern_einer_zelle(i,j,aktive_knoten);               % zugehörige Knotennummer unter den aktiven
    A_temp([lu ru ro lo],[lu ru ro lo]) += E;
  endfor

endfunction
