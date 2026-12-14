
# Reconstruction viewer

import numpy as np
import matplotlib.pyplot as plt
import os
from matplotlib.gridspec import GridSpec
from scipy.optimize import curve_fit

name = 'coincp1'
img_path = f'/home/kale-chen/Documents/CASToR/images/'
iteration = 3

# Thresholding adjusts maximum intensity to boost low intensity voxels and cap high intensity voxels
auto_threshold = True # If true maxthresh is not used
maxthresh = 0.0001 # Scales intensity below maxthresh to 0-1, above maxthresh becomes 1


dim = (64, 64, 64)
vox = (1, 1, 1)

trim = (12, 12, 12)


img = np.fromfile(os.path.join(img_path, name, f'{name}_it{iteration}.img'), dtype = np.float32).reshape(dim, order = 'F')
#img = np.fromfile(os.path.join(img_path, name, name + '_sensitivity.img'), dtype = np.float32).reshape(dim, order = 'F')
cmap = 'jet'

'''
Shouldn't need to change anything below here
'''

wsize = (dim[0] - 2 * trim[0], dim[1] - 2 * trim[1], dim[2] - 2 * trim[2])

img = np.flip(img, axis=1)
img = np.flip(img, axis=2)
img = img[trim[0]:-trim[0], trim[1]:-trim[1], trim[2]:-trim[2]]
fig = plt.figure(3, figsize = (10, 5))
ax = fig.add_subplot()
ax.hist(img.flatten(), bins = 100, histtype = 'step', color = 'blue')
if auto_threshold:
    auto_thresh = np.percentile(img.flatten(), 99.99)
    ax.vlines(auto_thresh, ymin = 0, ymax = np.max(plt.gca().get_yticks()), color = 'red', linestyles = 'dashed', label = f'Auto threshold: {auto_thresh:.2e}')
    maxthresh = auto_thresh
else:
    ax.vlines(maxthresh, ymin = 0, ymax = np.max(plt.gca().get_yticks()), color = 'red', linestyles = 'dashed', label = f'Set threshold: {maxthresh:.2e}')
ax.set_xlabel('Intensity')
ax.set_ylabel('Frequency')
ax.set_title('Voxel intensities')
ax.set_yscale('log')
ax.legend()
xticks = ax.get_xticks()
xlabels = [f"{x:.1e}" for x in xticks]
ax.set_xticklabels(xlabels)

# Define bounds for use in histogramming/heatmapping
xlower, xupper = (-dim[0] * vox[0] / 2 + trim[0] * vox[0], dim[0] * vox[0] / 2 - trim[0] * vox[0])
ylower, yupper = (-dim[1] * vox[1] / 2 + trim[1] * vox[1], dim[1] * vox[1] / 2 - trim[1] * vox[1])
zlower, zupper = (-dim[2] * vox[2] / 2 + trim[2] * vox[2], dim[2] * vox[2] / 2 - trim[2] * vox[2])

def applythresh(img2d):
    img2d = img2d * (1 / maxthresh)
    for i in range(len(img2d)):
        for j in range(len(img2d[i])):
            if img2d[i][j] > 1:
                img2d[i][j] = 1
    return img2d

plt.figure(0, figsize = (5, 5))
ax = plt.axes()
imgxy = img.mean(axis=2)
imgxy = applythresh(imgxy)
ax.imshow(imgxy.T, cmap=cmap, extent=(xlower, xupper, ylower, yupper))
ax.set_xlabel('x (mm)')
ax.set_ylabel('y (mm)')
ax.set_title('Transverse Sum (collapse z) it 1')

plt.figure(1, figsize = (5, 5))
ax = plt.axes()
imgxy = img.mean(axis=1)
imgxy = applythresh(imgxy)
ax.imshow(imgxy.T, cmap=cmap, extent=(xlower, xupper, zlower, zupper))
ax.set_xlabel('x (mm)')
ax.set_ylabel('z (mm)')
ax.set_title('Coronal Sum (collapse y) it 1')


# Sagittal (yz) - Add histogram above heatmap, y-axis aligned
fig = plt.figure(2, figsize=(5,5))
gs = GridSpec(2, 2, height_ratios=[1, 4], width_ratios=[4, 1], hspace=0, wspace=0)
axyzhm = fig.add_subplot(gs[1, 0])   # Heatmap
axyhist = fig.add_subplot(gs[0, 0], sharex=axyzhm) # x hist
axzhist = fig.add_subplot(gs[1, 1], sharey=axyzhm) # y hist
infobox = fig.add_subplot(gs[0, 1]) # infobox

def gaussian(x, a, b,c):
    return a * np.exp(-(x-b)**2 / (2*c**2))

# Heatmap
imgyz = img.mean(axis=0)
axyzhm.set_xlim(xlower, xupper)
axyzhm.set_ylim(zlower, zupper)
xyhm = axyzhm.imshow(
    imgyz.T,
    cmap=cmap, 
    extent=(xlower, xupper, zlower, zupper),
    aspect='auto',
)
axyzhm.set_xticks(np.linspace(xlower, xupper + 0.0001, 5))
axyzhm.set_yticks(np.linspace(zlower, zupper + 0.0001, 5))
axyzhm.grid(True, linewidth=0.5, color = 'white')
axyzhm.set_xlabel("y (mm)")
axyzhm.set_ylabel("z (mm)")

# y histogram
y_bins = np.linspace(ylower, yupper + 0.0001, wsize[1]+1)
bin_centers = 0.5 * (y_bins[:-1] + y_bins[1:])
print(len(bin_centers))
histy = imgyz.sum(axis = 1)
axyhist.step(bin_centers, histy, color='black', where='mid')
popty, pcov = curve_fit(gaussian, bin_centers, histy)
pr = np.linspace(popty[1] - 3 * popty[2], popty[1] + 3 * popty[2], 100)
axyhist.plot(pr, gaussian(pr, *popty), color='red')

# z hist
zbins = np.linspace(zlower, zupper + 0.0001, wsize[2]+1)
bin_centers = - (0.5 * (zbins[:-1] + zbins[1:]) - 0.5*vox[2])
histz = imgyz.sum(axis = 0)
axzhist.step(histz, bin_centers, color='black', where='mid') 
poptz, pcov = curve_fit(gaussian, bin_centers, histz)
pr = np.linspace(poptz[1] - 3 * poptz[2], poptz[1] + 3 * poptz[2], 100)
axzhist.plot(gaussian(pr, *poptz), pr, color='red')

text = f'FWHMy = {popty[2]*2.355:.2f} mm\nFWHMz = {poptz[2]*2.355:.2f} mm'
axyzhm.text(0.95, 0.95, text, fontsize=11, ha='right', va='top', color='red', transform=axyzhm.transAxes)

plt.setp(axyhist.get_xticklabels(), visible=False)
plt.setp(axyhist.get_xticklines(), visible=False)
plt.setp(axyhist.get_yticklabels(), visible=False)
plt.setp(axyhist.get_yticklines(), visible=False)
plt.setp(axzhist.get_xticklabels(), visible=False)
plt.setp(axzhist.get_xticklines(), visible=False)
plt.setp(axzhist.get_yticklabels(), visible=False)
plt.setp(axzhist.get_yticklines(), visible=False)
infobox.set_axis_off()
plt.suptitle('Sagittal (collapse x), photopeak only, 5.1e5 events')

plt.savefig(os.path.join(os.path.dirname(__file__),'..', 'writeup/imgs', f'goldenonlyyzhist.png'), dpi=300, bbox_inches='tight')

#plt.show()



