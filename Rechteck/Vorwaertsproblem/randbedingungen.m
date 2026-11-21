% Einarbeiten der Randbedingungen, beachte Homogenisierung, daher Nullränder
% -------------------------------------------------------------------------------------------------

function [A,f] = randbedingungen(n,A,f,randknoten,anzahl_randknoten)

  for i = 1:anzahl_randknoten
    globale_nummer = randknoten(i,3);
    A(globale_nummer,:) = 0; A(:,globale_nummer) = 0;           % 0 effizienter als zeros(n^2,1)
    A(globale_nummer,globale_nummer) = 1;
    f(globale_nummer) = 0;
  endfor

endfunction
