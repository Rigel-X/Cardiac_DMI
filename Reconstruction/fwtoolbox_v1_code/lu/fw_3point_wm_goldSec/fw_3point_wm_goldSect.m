%% Function name: fw_3point_wm_goldSect
%%
%% Description: Fat-water separation using golden section search
%%
%% 
%% Some properties:
%%   - Image-space
%%   - 2 species (water-fat) single-peak
%%   - Complex-fitting
%%   - Independent water/fat phase
%%   - Requires 3+ echoes at arbitrary echo times 
%%
%% Input: structures imDataParams and algoParams
%%   - imDataParams.images: acquired images, array of size[nx,ny,1,ncoils,nTE]
%%   - imDataParams.TE: echo times (in seconds)
%%   - imDataParams.FieldStrength: (in Tesla)
%%
%% Output: structure outParams
%%   - outParams.species(ii).name: name of the species (taken from algoParams)
%%   - outParams.species(ii).amps: estimated water/fat images, size [nx,ny,ncoils] 
%%   - outParams.fieldmap: field map (in Hz, size [nx,ny])
%%
%%

function outParams = fw_3point_wm_goldSect( imDataParams)

addpath('./multiResSep');
[wat, fat, psiHat] = multiResSep(imDataParams.TE, imDataParams.images, imDataParams.FieldStrength, 0);

outParams.species(1).name = 'water';
outParams.species(1).amps = abs(wat);
outParams.species(2).name = 'fat';
outParams.species(2).amps = abs(fat);
outParams.fieldmap = psiHat;
