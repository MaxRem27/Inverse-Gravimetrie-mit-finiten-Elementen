% Einarbeiten der Randbedingungen, beachte Homogenisierung, daher Nullränder
% -------------------------------------------------------------------------------------------------

function [A,f] = randbedingungen(n,A,f,randknoten,n_randknoten)

  for i = 1:n_randknoten
    num = randknoten(i,3);                                                      % Nummer unter den aktiven Knoten
    A(num,:) = 0; A(:,num) = 0;                                                 % 0 effizienter als zeros(n^2,1)
    A(num,num) = 1;
    f(num) = 0;
  endfor

endfunction
