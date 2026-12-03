function[x_full,y,T_full,T_center,q_bot_full,q_bot_total,q_top_full,q_top_total,x,M2]=ftoglass_ann_optim(M,N,W,H,k,lh,q_flux,w_free,htc_wake,htc_free,htc_amb,T_inf,T_amb)
    %inputs:
        %M = [-] number of x-nodes
        %N = [-] number of y-nodes
        %W = [m] half width of wall
        %H = [m] thickness of wall
        %k = [W/m-K] thermal conductivity
        %lh = [m] axial length of the wall slice (for q_bot_total, q_top_total)
        %q_flux = [W/m^2] heat flux into fluid
        %w_free = [m] total width of free stream
        %htc_wake = [W/m^2-K] average HTC for wake
        %htc_free = [W/m^2-K] average HTC for free stream
        %htc_amb = [W/m^2-K] average HTC for ambient natural convection
        %T_inf = [K] temperature of fluid (average film temperature for single phase flow)
        %T_amb = [K] temperature of ambient environment     
    %outputs:
        %x_full = [m] full x-position matrix
        %y = [m] full y-position matrix
        %T_full = [C] full temperature matrix of wall
        %q_bot_full, q_top_full = [W/m^2] heat flux to ambient / to the flow along x_full
        %q_bot_total, q_top_total = [W] heat to ambient / to the flow over the full width and length lh

    dx = W/(M-1); %[m] width of x-node
    dy = H/(N-1); %[m] width of y-node 
    x = ((1:M)-1)*dx; %[m] x-position of node i
    y = ((1:N)-1)*dy; %[m] y-position of node j 
    [~, M2] = min(abs(w_free/2 - x)); %index location of node closest to half width of free stream
    C =spalloc(M*N,M*N,5*M*N);
    % Top (wetted) surface: node i covers [xa(i), xb(i)] (half cells at
    % the edge x = 0 and at the centreline x = W). The free stream covers
    % [0, w_free/2], the wake [w_free/2, W]. Each top node gets the HTC
    % weighted by the fraction of its cell covered by the free stream.
        xa = max(x - dx/2, 0);
        xb = min(x + dx/2, W);
        fFree = min(max((w_free/2 - xa)./(xb - xa), 0), 1);         % [-] free stream coverage of each top node
        htc_top = fFree*htc_free + (1-fFree)*htc_wake;              % [W/m^2-K] HTC of each top node
        wTop = xb - xa;                                             % [m] width of each top/bottom node

%% Calculation of Temperature Matrix    
    % bottom left node
        C(1,1)=-(htc_amb*dx/2+k*dy/(2*dx)+k*dx/(2*dy));
        C(1,2)=k*dy/(2*dx);
        C(1,M+1)=k*dx/(2*dy);
        d(1,1)= -htc_amb*dx/2*T_amb;        
    % bottom boundary    
        C = C+sparse(2:(M-1),2:(M-1),-(htc_amb*dx+k*dy/dx+k*dx/dy),M*N,M*N);
        C = C+sparse(2:(M-1),(2:(M-1))+1,k*dy/(2*dx),M*N,M*N);
        C = C+sparse(2:(M-1),M+(2:(M-1)),k*dx/dy,M*N,M*N);
        C = C+sparse(2:(M-1),(2:(M-1))-1,k*dy/(2*dx),M*N,M*N);
        d(2:(M-1),1) = -htc_amb*dx*T_amb;    
    % bottom right corner
        C(M,M)=-(htc_amb*dx/2+k*dx/(2*dy)+k*dy/(2*dx));
        C(M,M+M)=k*dx/(2*dy);
        C(M,M-1)=k*dy/(2*dx);
        d(M,1)=-htc_amb*dx/2*T_amb;        
    % internal nodes
        i = repmat(2:(M-1),1,N-2);
        j = repelem(2:(N-1),M-2);                                % row index of each internal node (any M, N)
        C = C+sparse(M*(j-1)+i,M*(j-1)+i,-(2*k*dx/dy+2*k*dy/dx),M*N,M*N);
        C = C+sparse(M*(j-1)+i,M*(j-2)+i,k*dx/dy,M*N,M*N);
        C = C+sparse(M*(j-1)+i,M*(j-1)+i+1,k*dy/dx,M*N,M*N);
        C = C+sparse(M*(j-1)+i,M*(j)+i,k*dx/dy,M*N,M*N);
        C = C+sparse(M*(j-1)+i,M*(j-1)+i-1,k*dy/dx,M*N,M*N);
        d(M*(j-1)+i,1)=0;            
    % left side nodes
        j = 2:(N-1);
        C = C+sparse(M*(j-1)+1,M*(j-1)+1,-(k*dx/dy+k*dy/dx),M*N,M*N);
        C = C+sparse(M*(j-1)+1,M*(j-2)+1,k*dx/(2*dy),M*N,M*N);
        C = C+sparse(M*(j-1)+1,M*(j-1)+2,k*dy/dx,M*N,M*N);
        C = C+sparse(M*(j-1)+1,M*(j)+1,k*dx/(2*dy),M*N,M*N);
        d(M*(j-1)+1,1) = 0;        
    % right side nodes
        j = 2:(N-1);
        C = C+sparse(M*(j-1)+M,M*(j-1)+M,-(k*dx/dy+k*dy/dx),M*N,M*N);
        C = C+sparse(M*(j-1)+M,M*(j)+M,k*dx/(2*dy),M*N,M*N);
        C = C+sparse(M*(j-1)+M,M*(j-1)+M-1,k*dy/dx,M*N,M*N);
        C = C+sparse(M*(j-1)+M,M*(j-2)+M,k*dx/(2*dy),M*N,M*N);
        d(M*(j-1)+M,1) = 0;        
    % top left corner
        C(M*(N-1)+1,M*(N-1)+1)=-(k*dx/(2*dy)+k*dy/(2*dx)+htc_top(1)*dx/2);
        C(M*(N-1)+1,M*(N-2)+1)=k*dx/(2*dy);
        C(M*(N-1)+1,M*(N-1)+2)=k*dy/(2*dx);
        d(M*(N-1)+1,1)=-(htc_top(1)*dx/2*T_inf+q_flux*dx/2);
     % top interior nodes (free stream, wake and the interface node)
        i=2:(M-1);
        C = C+sparse(M*(N-1)+i,M*(N-1)+i,-(k*dx/dy+k*dy/dx+htc_top(i)*dx),M*N,M*N);
        C = C+sparse(M*(N-1)+i,M*(N-2)+i,k*dx/dy,M*N,M*N);
        C = C+sparse(M*(N-1)+i,M*(N-1)+i+1,k*dy/(2*dx),M*N,M*N);
        C = C+sparse(M*(N-1)+i,M*(N-1)+i-1,k*dy/(2*dx),M*N,M*N);
        d(M*(N-1)+i,1) = -(htc_top(i)*dx*T_inf+q_flux*dx);
      % top right corner
        C(M*N,M*N)=-(k*dx/(2*dy)+k*dy/(2*dx)+htc_top(M)*dx/2);
        C(M*N,M*(N-2)+M)=k*dx/(2*dy);
        C(M*N,M*(N-1)+M-1)=k*dy/(2*dx);
        d(M*N,1)=-(htc_top(M)*dx/2*T_inf+q_flux*dx/2);
    % solution for temperature matrix
        S = C\d;
        T = reshape(S,M,N)-273.15; %[C] temperature matrix of wall
    % matrices for full plate (rather than half)
        x_left  = W - x(end:-1:1);     % gives 0 → W
        x_right = W + x;               % gives W → 2W
        x_full  = [x_left, x_right];   % final domain: 0 → 0.036
        T_right  = T(end:-1:1, :);      % mirror right half
        T_left = T;                   % original is the left half
        T_full  = [T_left; T_right];   % stack vertically in x direction
    % calculation for external centerline temperature
        T_center = T(M,1);
        
  %% Calculation of Heat Transfer
  % Local heat fluxes [W/m^2] over the full width (mirrored half), and
  % totals [W] over the full width and the axial length lh. The node
  % widths wTop are half cells at x = 0 and at the centreline, so the
  % mirrored centreline node is counted once overall.
    % heat transferred through bottom boundary
        q_bot = htc_amb*(T_amb-(T(:,1)+273.15));
        q_bot_full = abs([q_bot; q_bot(end:-1:1,:)]);
        q_bot_total = 2*sum(abs(q_bot).*wTop(:))*lh;
     % heat transferred through top boundary (energy balance check)
        q_top = htc_top(:).*(T_inf-(T(:,N)+273.15));
        q_top_full = abs([q_top; q_top(end:-1:1,:)]);
        q_top_total = 2*sum(abs(q_top).*wTop(:))*lh;
end
        
 
        
    
    
    
    
    
    
    
    
    
    
    
    
    