function [ H, G, F ] = hessiano( fn, x0 )

   dim = length(x0);
   G = zeros( size(x0) );
   H = zeros( dim, dim );
   
   for i = 1:dim
       for j = 1:dim
         
           if i == j % Diagonal Principal
               
               % Dual Extendido
               XX = cell( size(x0) );
               for k = 1:dim
                   if k == i
                       XX{k} = DualE( x0(k),1,0 );
                   else
                       XX{k} = x0(k);
                   end
               end
               
               YY = fn( XX );
               F = YY.f;
               G(i) = YY.D;
               H(i,i) = YY.DD;
               
           else % Fuera de la Diagonal Principal
               
               % Hiper Duales
               XX = cell( size(x0) );
               for k = 1:dim
                   if k == i
                       XX{k} = DualH( x0(k),1,0,0 );
                   elseif k == j
                       XX{k} = DualH( x0(k),0,1,0 );
                   else
                       XX{k} = x0(k);
                   end
               end
               
               YY = fn( XX );
               H(i,j) = YY.DD;
              
           end
           
       end
   end