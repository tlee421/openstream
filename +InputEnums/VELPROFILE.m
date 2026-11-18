classdef VELPROFILE
    %OBSWSPLIT Enumeration of film velocity profile models
    %
    % This class defines the available :attr:`Inputs.Model.VELPROFILE`
    % film velocity profile models used for calculating BASEFILM model for OBSWSPLIT. This model selects what velocity profile you
    % want to integrate in determining the basefilm mass flow rate. 
    %
    % Models:
    %
    % - NUSSELT: Nusselt falling film velocity profile
    % - LINEAR: Linear velocity profile with average velocity assumed to be velocity computed by momentum conservation equation
    % - UNIFORM: Assumed uniform velocity profile with velocity everywhere equal to value computed by momentum conservation equation

    enumeration
        NUSSELT              % Nusselt velocity profile
        LINEAR               % Linear velocity profile
        UNIFORM              % Uniform velocity profile 
    end
end