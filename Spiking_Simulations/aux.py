import numpy as np
import matplotlib.pyplot as plt
import struct
from operator import itemgetter
import time
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.colors import LinearSegmentedColormap

current_version = (0,8,3)
class AurynBinaryFile:
    '''
    This class is the abstract base class to access binary Auryn files.
    '''

    def unpack(self, data):
        return struct.unpack(self.data_format, data)

    def read_frames(self, bufsize):
        return self.datafile.read(bufsize*self.frame_size)


    def get_frame(self,idx):
        '''
        Returns decoded contents of a frame with index idx as tuple 
        '''
        pos = idx*self.frame_size
        self.datafile.seek(pos,0)
        data = self.datafile.read(self.frame_size)
        frame = self.unpack(data)
        return frame

    def get_frame_time(self, idx):
        '''
        Returns decoded time of a frame with index idx.
        '''
        at, _ = self.get_frame(idx)
        ft = at*self.timestep
        return ft


    def find_frame(self, time=0):
        '''
        Find frame index of given time by bisection.
        '''
        idx_lo = 1 
        idx_hi = self.last_frame+1
        while idx_lo+1<idx_hi:
            pivot = (idx_lo+idx_hi)//2
            ft = self.get_frame_time(pivot)
            if ft<=time:
                idx_lo = pivot
            else:
                idx_hi = pivot

        return idx_lo


    def find_frame_interval(self, t_start, t_stop):
        """ Converts a temporal interval t_start <= x < t_stop (following numpy convention) into a frame index interval """
        idx_start = self.find_frame( t_start )
        idx_stop  = self.find_frame( t_stop ) 
        while idx_start < self.last_frame and self.get_frame_time(idx_start) < t_start:
            idx_start += 1
        while idx_stop > idx_start and self.get_frame_time(idx_stop) > t_stop:
            idx_stop -= 1
        return idx_start, idx_stop


    def refresh(self):
        ''' Reload file internal properties in case the file has changed'''

        # Reader spk file header
        data = self.datafile.read(self.frame_size)
        if not data:
            print("Warning! Empty file %s"%self.filename)
            self.last_frame = 0
            self.num_data_frames = 0
            self.t_min = 0
            self.t_max = 0
            return 

        self.header = struct.unpack(self.data_format, data)
        self.timestep = 1.0/self.header[0]
        version_code = int(self.header[1])%1000
        # TODO add header signature checks
        self.file_version = ((version_code%1000)//100, (version_code%100)//10, version_code%10 )
        if self.class_version != self.file_version:
            print("Warning! Version mismatch between the decoding tool and the file version.")
            print("AurynBinarySpikeFile %s"%str(self.class_version))
            print("Fileversion %s"%str(self.file_version))

        # Determine size of file
        self.datafile.seek(0,2)
        self.filesize = self.datafile.tell()
        self.last_frame = self.filesize//self.frame_size-1 # frame number starts at 0
        self.num_data_frames = self.last_frame
        self.datafile.seek(self.frame_size,0)
        if self.debug:
            print("Filesize %i"%self.filesize)
            print("Number of frames %i"%self.num_data_frames)

        # Determine min and max time
        at,val = self.get_frame(1)
        self.t_min = at*self.timestep
        at,val = self.get_frame(self.last_frame)
        self.t_max = at*self.timestep


    def open_file(self):
        self.frame_size = struct.calcsize(self.data_format)
        try:
            self.datafile = open(self.filename, "rb")
        except IOError:
            print("Oops! Could not open file %s. Invalid file name."%self.filename)
            raise ValueError

        self.refresh()

class AurynBinarySpikeFile(AurynBinaryFile):
    '''
    This class gives abstract access to binary Auryn spike raster file (spk).

    Public methods:
    get_spikes: extracts spikes (tuples of time and neuron id) for a given temporal range.
    get_spike_times: extracts the spike times of a single unit and a given temporal range.
    '''
    def __init__(self, filename, debug_output=False):
        # These params might have to adapted ot different Auryn datatypes and versions
        self.data_format = "@II"
        self.class_version = current_version

        self.debug = debug_output
        self.filename = filename
        self.open_file()

    def get_spikes( self, t_start=0.0, t_stop=1e32, max_id=1e32, last=None ):
        if self.num_data_frames==0: return []
        if last is not None:
            t_stop  = self.t_max
            t_start = self.t_max-last
        idx_start, idx_stop = self.find_frame_interval(t_start, t_stop)
        start_pos = (idx_start)*self.frame_size
        num_elements = idx_stop-idx_start+1
        if num_elements<=0: return []

        self.datafile.seek(start_pos,0)
        data = self.datafile.read(num_elements*self.frame_size)

        spikes = []
        for i in range(num_elements):
            at, nid = struct.unpack_from(self.data_format, data, i*self.frame_size)
            if nid<max_id:
                spikes.append((self.timestep*at, nid))

        return spikes

    def get_spike_counts( self, t_start=0.0, t_stop=1e32, min_size=1 ):
        idx_start = self.find_frame( t_start )
        idx_stop = self.find_frame( t_stop )
        start_pos = idx_start*self.frame_size
        num_elements = idx_stop-idx_start

        self.datafile.seek(start_pos,0)
        data = self.datafile.read(num_elements*self.frame_size)

        counts = np.zeros(min_size)
        for i in range(num_elements):
            at, nid = struct.unpack_from(self.data_format, data, i*self.frame_size)
            if nid >= len(counts):
                counts.resize(nid+1)
            counts[nid] += 1
        return counts

    def get_firing_rates( self, t_start=0.0, t_stop=1e32, min_size=1 ):
        return self.get_spike_counts( t_start, t_stop, min_size )/(t_stop-t_start)

    def get_last( self, seconds=1.0 ):
        ''' Returns the last x seconds of spikes'''
        return self.get_spikes(t_start=self.t_max-seconds)

    def get_spike_times( self, neuron_id=0, t_start=0, t_stop=1e32 ):
        idx_start = self.find_frame( t_start )
        idx_stop = self.find_frame( t_stop )

        idx_cur = idx_start
        start_pos = idx_start*self.frame_size
        self.datafile.seek(start_pos,0)

        bufsize = 1024*1024
        spike_times = []
        while idx_cur < idx_stop:
            if idx_stop-idx_cur<bufsize:
                bufsize = idx_stop-idx_cur
            idx_cur = idx_cur+bufsize
            data = self.read_frames(bufsize)
            for i in range(bufsize):
                at, nid = struct.unpack_from(self.data_format, data, i*self.frame_size)
                if nid==neuron_id:
                    spike_times.append(self.timestep*at)
        return spike_times


def get_spike_dict(sts_AurynBinarySpikeFile=None, n_neurons=4096, t_start=0, t_stop=1e32):
    """
    sts_AurynBinarySpikeFile: AurynBinarySpikeFile.get_spikes (see Auryn, python tools). 2D list, with spiketime and neuron id
    outputs: dictionary with sts["neuron_num"] = [times in sec] (1D numpy array) 
    """
    sts = dict()
    for i in range(n_neurons):
        sts[str(i)] = np.array([])
    start_time = time.time()
    spikes_tupple = sts_AurynBinarySpikeFile.get_spikes(t_start=t_start, t_stop=t_stop, max_id=n_neurons)
    # print(time.time() - start_time, 's to extract spikes')
    spikes_tupple = sorted(spikes_tupple,key=itemgetter(1)) #sort spikes by their neuron id
    # print(time.time() - start_time, 's to sorted spikes')
    n_spikes = len(spikes_tupple)
    spike_num = 0
    while spike_num < n_spikes:
        current_neuron = spikes_tupple[spike_num][1]
        spike_start = spike_num
        while (spike_num < n_spikes) and (spikes_tupple[spike_num][1] == current_neuron):
            spike_num += 1
        sts[str(current_neuron)] = np.array([spikes_tupple[i][0] for i in [j for j in range(spike_start, spike_num)]])
    # print(time.time() - start_time, 's to put in dict')
    return(sts)

def plot_raster(sts, neuron_indices, t_lim=None, save_path=None, fontsize=20, color="black", x_label="", y_label="", markersize=0.05, 
figsize=(20, 3), font="arial", ax=None, x_ticks=None, x_ticklabels=None, y_ticks=None, y_ticklabels=None, tickwidth=2,
axwidth=3, dpi=200, ylabel_xloc=-0.1, ylabel_yloc=0.15, xlabel_xloc=0.4, xlabel_yloc=-0.1):
    n_to_plot = len(neuron_indices)
    if ax == None:
        fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    ct = 0
    for neuron_num in neuron_indices:
        # ax.plot(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linestyle='', marker='.',color=color, markersize=markersize)
        ax.scatter(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linewidths=0, color=color, s=markersize, edgecolors=None, marker='o')
        ct += 1
    if t_lim is not None:
        ax.set_xlim([t_lim[0], t_lim[1]])
    if (t_lim is None) and (x_ticks is not None):
        ax.set_xlim([x_ticks[0], x_ticks[-1]])
    if x_ticks is None:
        ax.set_xticks([t_lim[0], t_lim[1]])
    else:
        ax.set_xticks(x_ticks)
    if x_ticklabels is not None:
        ax.set_xticklabels(x_ticklabels)

    if x_label is not None:
        ax.plot((0.45, 0.55), (-0.05, -0.05), transform=ax.transAxes, color="black", clip_on=False, linewidth=axwidth)
        fig.text(xlabel_xloc, xlabel_yloc, x_label, fontsize=fontsize, fontname=font, ha='center')

    if y_label is not None:
        ax.plot((-0.05, -0.05), (0.45, 0.55), transform=ax.transAxes, color="black", clip_on=False, linewidth=axwidth)
        fig.text(ylabel_xloc, ylabel_yloc, y_label, fontsize=fontsize, fontname=font, rotation=90, ha='center')

    ax.set_ylim([-1, n_to_plot + 0.1])
    if y_ticks is None:
        ax.set_yticks([0, n_to_plot])
    else:
        ax.set_yticks(y_ticks)
    if y_ticklabels is not None:
        ax.set_yticklabels(y_ticklabels)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.tick_params(width=tickwidth, labelsize=fontsize, length=tickwidth*2, pad = 10)
    ax.tick_params(axis='y', pad = 0)

    
    
    if save_path!=None and ax != None: 
        fig.savefig(save_path+".png", format='png', dpi=800, transparent=True, bbox_inches='tight')
    return(ax)

def plot_input_raster(sts, neuron_indices, t_lim=None, fontsize=10, color="black", x_label="", y_label="", 
                      markersize=0.05, figsize=(20, 3), font="arial", x_ticks=None, x_ticklabels=None, x_tickspad=0,
                      y_ticks=None, y_ticklabels=None, y_tickspad=0, tickwidth=2, dpi=600):
    """
    Make a raster plot from an array of spike times

    args: sts dict key=neuron_id value = np.array(float) spiketimes
          neurons_ids list(int)
          t_lim = [t_min,t_max] float in seconds OR "default" 
          save_path str: if not "" will same the figure
          other args are cosmetic kwargs from matplotlib, see matplotlib documentation

    returns: matplotlib axis
    """
    n_to_plot = len(neuron_indices)
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    ct = 0
    for neuron_num in neuron_indices:
        # ax.plot(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linestyle='', marker='.',color=color, markersize=markersize)
        ax.scatter(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linewidths=0, color=color, s=markersize, edgecolors=None, marker='.')
        ct += 1
    if t_lim is not None:
        ax.set_xlim([t_lim[0], t_lim[1]])
    if (t_lim is None) and (x_ticks is not None):
        ax.set_xlim([x_ticks[0], x_ticks[-1]])
    if x_ticks is None:
        ax.set_xticks([t_lim[0], t_lim[1]])
    else:
        ax.set_xticks(x_ticks)
    if x_ticklabels is not None:
        ax.set_xticklabels(x_ticklabels)
    ax.set_xlabel(x_label, fontsize=fontsize, fontname=font, labelpad = 0)
    
    ax.set_ylim([0, n_to_plot + 0.1])
    if y_ticks is None:
        ax.set_yticks([0, n_to_plot])
    else:
        ax.set_yticks(y_ticks)
    if y_ticklabels is not None:
        ax.set_yticklabels(y_ticklabels)
    ax.set_ylabel(y_label, fontsize=fontsize, fontname=font, labelpad = 0)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.tick_params(width=tickwidth, labelsize=fontsize, length=tickwidth*2, pad=x_tickspad)
    ax.tick_params(axis='y', pad=y_tickspad)
    plt.show()
    return()

def get_mean_firing_rate(sts_AurynBinarySpikeFile, t_start=0, t_stop=10, dt=1, n_neurons=4096):
    bins = np.arange(t_start, t_stop, dt)
    rate = np.zeros(len(bins))
    for i in range(len(bins)):
        rate[i] = len(sts_AurynBinarySpikeFile.get_spikes(t_start=bins[i], t_stop=bins[i]+dt, max_id=n_neurons))
    return(rate/n_neurons)

def get_engram_neurons(spiketimes, start_times, duration=1, n_tot_stim=7, frac_size_engram=0.1, n_neurons=4096):
    n_engrams = n_tot_stim
    n_neurons_per_engrams = int(frac_size_engram*n_neurons)
    engrams = np.zeros((n_engrams,n_neurons_per_engrams), dtype=int)

    #for each stimulus, pick the top N most active neurons (given by frac_size)
    for stim_num in range(n_tot_stim):
        #get individual firing rates
        rs = get_individual_rates(spiketimes, start_times[stim_num], 
                                        start_times[stim_num] + duration, n_neurons=n_neurons)
        sorted_array = np.argsort(rs)
        engrams[stim_num] = sorted_array[-n_neurons_per_engrams:]

    engrams_dict = dict()
    for i in range(n_engrams):
        engrams_dict[str(i)] = np.array(engrams[i])
    return(engrams_dict)

def get_individual_rates(spiketimes, start, stop, n_neurons=4096):
        """
        Compute the the firing of each recorded (excitatory) neuron 
        between start and stop
        """
        rates = np.zeros(n_neurons)
        for neuron in range(n_neurons):
            rates[neuron] =  np.sum(np.logical_and(start<=spiketimes[str(neuron)], 
                                                   spiketimes[str(neuron)]<=stop))/(stop-start)
        return(rates)

def translate_engram(engram): #weights in auryn start from 1 to n_neurons, not 0 to n_neurons-1, so we adjust neuron numbers here
    translated_engram = dict()
    for key in engram.keys():
        translated_engram[key] = np.array([i + 1 for i in engram[key]])
    return(translated_engram)

def get_non_engrams(list_stim_consider, engram_dict, n_neurons=4096):
    ind_engram_neurons = []
    for stim_num in list_stim_consider:
        ind_engram_neurons += list(engram_dict[str(stim_num)])
    ind_engram_neurons = np.unique(ind_engram_neurons)
    non_engram_neurons = []
    for neuron in range(n_neurons):
        if neuron not in ind_engram_neurons:
            non_engram_neurons.append(neuron)
    return(np.array(non_engram_neurons))


def plot_raster_w_engrams_sep_background(sts, neuron_labels=None, n_recorded=None, t_start_each_stim = None, n_tot_stim=7,
                          x_lim=None, y_lim=None, fontsize=20, colors_raster=None, colors_label=None, ontime=None,
                x_label="", y_label="", markersize=0.05, figsize=(20, 3), linewidth_stim_line=3,
                font="DejaVu Sans", x_ticks=None, x_ticklabels=None, y_ticks=None, y_stim_line=None, lag_engr_bg=20, lag_engr_engr=5, ind_engram_to_plot = [0,1,2,3,4],
                y_ticklabels=None, tickwidth=2, axwidth=3, dpi=200, ylabel_xloc=-0.1,
                ylabel_yloc=0.15, xlabel_xloc=0.4, xlabel_yloc=-0.1, y_bar_xloc=-0.1, y_bar_ylocs=[2.85/7, 3.6/7], cartoon=False):

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    ct = 0
    for label_num in ind_engram_to_plot:
        neurons_to_plot = np.argwhere(neuron_labels==label_num).flatten()
        for neuron_num in neurons_to_plot:
            ax.scatter(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linewidths=0, color=colors_raster[label_num], s=markersize, edgecolors=None, marker='o')
            ct += 1
        ct += lag_engr_engr
    
    # plot background activity
    neurons_to_plot = np.argwhere(neuron_labels==10).flatten()
    ct += lag_engr_bg
    for neuron_num in neurons_to_plot:
        ax.scatter(sts[str(neuron_num)], np.full(len(sts[str(neuron_num)]), ct), linewidths=0, color=colors_raster[-1], s=markersize, edgecolors=None, marker='o')
        ct += 1


    if x_lim is not None:
        ax.set_xlim(x_lim)
    if (x_lim is None) and (x_ticks is not None):
        ax.set_xlim([x_ticks[0], x_ticks[-1]])
    if x_ticks is None:
        ax.set_xticks([x_lim[0], x_lim[1]])
    else:
        ax.set_xticks(x_ticks)
    if x_ticklabels is not None:
        ax.set_xticklabels(x_ticklabels)

    for i,t in enumerate(t_start_each_stim):
        ax.plot([t,t+ontime], [y_stim_line+lag_engr_bg+4*lag_engr_engr,y_stim_line+lag_engr_bg+4*lag_engr_engr], color=colors_label[i%n_tot_stim], linewidth=linewidth_stim_line,
                solid_capstyle="butt")

    if x_label is not None:
        fig.text(xlabel_xloc, xlabel_yloc, x_label, fontsize=fontsize, fontname=font, ha='center')

    if y_label is not None:
        ax.plot([y_bar_xloc, y_bar_xloc], y_bar_ylocs, transform=ax.transAxes, color="black", clip_on=False, linewidth=axwidth)
        fig.text(ylabel_xloc, ylabel_yloc, y_label, fontsize=fontsize, fontname=font, rotation=90, ha='center')

    if y_lim is not None:
        ax.set_ylim(y_lim)
    else:
        ax.set_ylim([-1, n_recorded + 0.1])
    if y_ticks is None:
        ax.set_yticks([0, n_recorded])
    else:
        ax.set_yticks(y_ticks)
    if y_ticklabels is not None:
        ax.set_yticklabels(y_ticklabels)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.tick_params(width=tickwidth, labelsize=fontsize, length=tickwidth*2, pad = 10)
    ax.tick_params(axis='y', pad = 0)

    print(ct)

    if cartoon:
        plt.gca().set_axis_off()
        plt.subplots_adjust(top = 1, bottom = 0, right = 1, left = 0, 
                    hspace = 0, wspace = 0)
        plt.margins(0,0)
        plt.savefig("/Users/bcfx/Downloads/cartoon_raster.png")
    return

def load_w_mat(filename):
    """
    loads a full weight matrix from file as a dictionnary. weight matrix itself stored as a structured array
    Format: np.array([int pre, int post, float weight])
    Careful: Matrix market format starts at 1
    w["n_from"] int
    w["n_to"] int
    w["n_w_non_zero"] int
    w["w"] array(dtype=('pre',np.uint16),('post',np.uint16),('w',np.float32))
    """    
    start = time.time()
    
    with open(filename) as file:
        for i, line in enumerate(file):
            aux = line.split(" ")
            if i >= 6:
                ws["w"][i-6] = (int(aux[0]), int(aux[1]), float(aux[2]))
            elif i < 5:
                pass
            elif i == 5:
                n_from = int(aux[0])
                n_to = int(aux[1])
                n_w_non_zero = int(aux[2])
                print("matrix found from", n_from, "to", n_to, "neurons.", np.round(n_w_non_zero/n_from/n_to*100, 2), "% sparsity")
                ws = dict()
                ws["n_from"]=n_from
                ws["n_to"]=n_to
                ws["n_w_non_zero"]=n_w_non_zero
                dt = np.dtype([('pre',np.uint16),('post',np.uint16),('w',np.float32)])
                ws["w"]=np.zeros( (ws["n_w_non_zero"],), dt )
            
    end =  time.time()
    return(ws)

def plot_engram_matrix(w=None, pre_engrams=None, post_engrams=None, 
                       engrams_to_plot=None,
                       N_familiar=None, dpi=600,
                       labels=['n1', 'n2', 'f1', 'f2', 'f3', 'f4', 'f5'],
                       mean_weight=None,
                v_lim = None, figsize=(5,5), save_path=None, cmap="cividis",xlabel="post", xlabelpad=0, xticklabelpad=0, rotation_xticks=0,
                ylabel="pre", ylabelpad=0, yticklabelpad=0,
                axwidth=2, font = "DejaVu Sans", fontsize=15, ax=None, cbarticks=None, cbarticklabels=[''], cbarlabel=None): 
    
    # Making matrix
    n_patterns = len(engrams_to_plot)
    # x = ["n"+str(i+1) for i in range(n_patterns-N_familiar)] + ["f"+str(i+1) for i in range(N_familiar)]
    
    z=np.zeros((n_patterns, n_patterns))
    for i, pre_stim in enumerate(engrams_to_plot):
        for j, post_stim in enumerate(engrams_to_plot):
            z[i,j] = get_mean_weight(w, pre_engrams[str(pre_stim)], post_engrams[str(post_stim)])

    # z[1,0]=10

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    
    if v_lim is None:
        v_lim = [np.min(z), np.max(z)]
    print(np.min(z), np.mean(z), np.max(z))

    if mean_weight is not None:
        dmax = np.max(np.abs(z-mean_weight))
        v_lim = [np.max([mean_weight-dmax,0]), mean_weight+dmax]
        cbarticks = [np.max([mean_weight-dmax,0]), mean_weight, mean_weight+dmax]
        cbarticklabels = [str(np.round(np.max([mean_weight-dmax,0]), 2)), cbarticklabels[0], str(np.round(mean_weight+dmax,2))]
        if mean_weight-dmax < 0: #weights can't be egative, truncate teh colormap so that mean weight is still white
            cmap = truncate_colormap(cmap, minval= 0.5 - mean_weight/dmax/2, maxval=1)
            # print(cbarticks, mean_weight/dmax, dmax)

    ax.set_xlabel(xlabel, fontsize=fontsize, fontname=font, labelpad=xlabelpad)
    ax.xaxis.set_label_position('top')
    ax.set_ylabel(ylabel, fontsize=fontsize, fontname=font, labelpad=ylabelpad)
    
    matrice = ax.imshow(z, vmin=v_lim[0], vmax=v_lim[1], cmap=plt.get_cmap(cmap))
    
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation = rotation_xticks)
    ax.tick_params(axis='x', which='major', pad=xticklabelpad)
    ax.set_yticks(np.arange(len(labels)))
    ax.set_yticklabels(labels)
    ax.tick_params(axis='y', which='major', pad=yticklabelpad)
    
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="10%", pad=0.05)
    cbar = plt.colorbar(matrice, cax=cax, drawedges=False)
    if cbarticks is not None:
        cbar.set_ticks(cbarticks)
    if cbarticklabels is not None:
        cbar.ax.set_yticklabels(cbarticklabels)
        cbar.ax.yaxis.set_tick_params(pad=1)
    cbar.set_label(label=cbarlabel, size=fontsize)
    cbar.outline.set_color('black')
    cbar.outline.set_linewidth(axwidth)
    cbar.ax.tick_params(labelsize=fontsize, width=axwidth, length=2*axwidth)
    
    ax.spines['top'].set_linewidth(axwidth)
    ax.spines['right'].set_linewidth(axwidth)
    ax.spines['bottom'].set_linewidth(axwidth)
    ax.spines['left'].set_linewidth(axwidth)
    ax.tick_params(width=axwidth, labelsize=fontsize, length=2*axwidth, top=True, bottom=False, labeltop=True, labelbottom=False)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)
    if save_path!=None and ax != None: 
        fig.savefig(save_path+ ".png", format='png', dpi=800, transparent=True, bbox_inches='tight')
    plt.show()
    return()

def get_mean_weight(w, pre_targets, post_targets):
    pre_w_ind = np.in1d(w["w"]['pre'], pre_targets)
    post_w_ind = np.in1d(w["w"]['post'], post_targets)
    pre_and_post_w_ind = np.logical_and(pre_w_ind, post_w_ind)
    return(np.mean(w["w"]['w'][pre_and_post_w_ind]))

def truncate_colormap(cmap, minval=0.0, maxval=1.0, n=256):
    """Truncate a colormap to a subrange [minval, maxval]."""
    new_cmap = LinearSegmentedColormap.from_list(
        f"trunc({cmap.name},{minval:.2f},{maxval:.2f})",
        cmap(np.linspace(minval, maxval, n))
    )
    return new_cmap

def plot_mean_std_wmon(mean=None, std=None, bin_size=None, x_lim=None, y_lim=None,
                   color_mean="#6a3d9a", color_std="#b15928", x_label=None, y_label=None, bbox_to_anchor=(1, 0.8), labelspacing=1.5,
                   axwidth=3, fontsize=15, figsize=(5, 2), font = "arial", logx=False, logy=False, ncol=1, columnspacing=0,
                   x_ticks=None, x_ticklabels=None, y_ticks=None, y_ticklabels=None, rotation=0, linewidth=3, dpi=600):
   
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

    ts = np.arange(0,len(mean)*bin_size, bin_size)
    
    line1, = ax.plot(ts, mean, color=color_mean, linewidth=linewidth, label=r'$mean$')
    line2, = ax.plot(ts, std, color=color_std, linewidth=linewidth, label=r'$std$')

    if logx:
        ax.set_xscale('log')
        ax.tick_params(axis='x', which="minor", width=0.5*linewidth, labelsize=0, labelcolor='w', length=1.5*linewidth)
    if logy:
        ax.set_yscale('log')
        ax.tick_params(axis='y', which="minor", width=0.5*linewidth, labelsize=0, labelcolor='w', length=1.5*linewidth)
    
    ax.set_xlim(x_lim)
    ax.set_xticks(x_ticks)
    if x_ticklabels is not None:
        ax.set_xticklabels(x_ticklabels, rotation = rotation)
    ax.set_xlabel(x_label, fontsize=fontsize, fontname=font, labelpad = 0)
    
    if y_lim is not None:
        ax.set_ylim([y_lim[0], y_lim[1]])
        ax.set_yticks([y_lim[0], y_lim[1]])
    if y_ticks is not None:
        ax.set_yticks(y_ticks)
    if y_ticklabels is not None:
        ax.set_yticklabels(y_ticklabels)
    ax.set_ylabel(y_label, fontname=font, fontsize=fontsize, labelpad = 0)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_linewidth(axwidth)
    ax.spines['left'].set_linewidth(axwidth)
    ax.tick_params(width=axwidth, labelsize=fontsize, length=2*axwidth)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)
        
    legend = ax.legend(handles=[line1, line2], loc='upper left', bbox_to_anchor=bbox_to_anchor, 
              fontsize=fontsize, ncol=ncol, frameon=False,
              borderpad=0, labelspacing=labelspacing, handlelength=0.5, 
              columnspacing=columnspacing, handletextpad=0.5, borderaxespad=0.6)
        
    return()


def get_mean_std_w_monitor(w_dict, n_to_consider=0):
    w_means = np.mean(w_dict["w"], axis = 0)
    w_stds = np.std(w_dict["w"], axis = 0)
    return(w_means, w_stds)

def get_weights_auryn(filename, bin_size="default"):
    f = open(filename, "r")
    lines = f.readlines()
    n_neurons = len(lines[0].split(" "))-2
    n_ts = len(lines)
    
    #get the binning at which the weights were recorded
    if n_ts<2:
        raise Exception("not enough weights in the input file")
    else:
        orig_bin_size = float(lines[1].split(" ")[0]) - float(lines[0].split(" ")[0])
    
    #extract the weights at the recording bin_size
    if bin_size == "default":
        ts = np.zeros(n_ts)
        weights = np.zeros((n_neurons, n_ts))
        for i in range(n_ts):
            aux_ar = np.array(lines[i].split(" ")[:-1]).astype(float)
            ts[i] = aux_ar[0]
            weights[:,i] = aux_ar[1:]
    
    #if we want a specific binning of the timepoints
    else:
        #check that this binning is legit
        if bin_size < orig_bin_size:
            raise ValueError('bin size is smaller than the recording')
        t_start = float(lines[0].split(" ")[0])
        t_stop = float(lines[-1].split(" ")[0])
        ts = np.arange(t_start, t_stop, bin_size)
        weights = np.zeros((n_neurons, len(ts)))
        current_ts_index = 0
        for i in range(n_ts):
            t = float(lines[i].split(" ")[0])
            if t >= ts[current_ts_index]:
                weights[:,current_ts_index] = np.array(lines[i].split(" ")[1:-1]).astype(float)
                current_ts_index += 1
                if current_ts_index == len(ts):
                    break
                    
    w_dict = dict()
    w_dict['t'] = ts
    w_dict['w'] = weights
    return(w_dict)

def get_inds_remove_test(ts, list_starts, list_ends):
    """
    given a list of timepoints, returns another list of time points with all indices between [list_starts[i], list_ends[i]] removed
    ts np.array list of time points of a simulation
    list_starts: list of time points at which test sessions start
    list_ends: list of time points at which a test sessions end. list_ends[i] should be < list_starts[i+1] otherwise horrible things will happen
    """
    inds_t_pruned = np.zeros(len(ts), dtype=bool) + 1
    for test_session in range(len(list_starts)):
        inds = np.where(np.logical_and(ts >= list_starts[test_session],ts <= list_ends[test_session]))[0]
        inds_t_pruned[inds] = 0
    return(np.where(inds_t_pruned==True)[0])

def plot_pop_rate_E_I(re=None, ri=None, ts=None, t_lim=None, r_lim=None, color_e="#008080", color_i="blue",  x_label=None, y_label=r'$r_{pop} \; (Hz)$', 
ax=None, linewidth=3, axwidth=3, fontsize=20, figsize=(5, 2), font = "DejaVu Sans", bbox_to_anchor=(1, 0.8), columnspacing=1, label1 = 'exc', label2='inh',
x_ticks=None, x_ticklabels=None, y_ticks=None, y_ticklabels=None, dpi=600):
    """
    makes a plot of the popualtion firing rate across time

    args: rs np.array(float)
          ts np.array(float) same size as rs
          t_lim = [t_min,t_max] float: in seconds, otherwise "default"
          r_lim = [r_min, r_max] float: Hz, otherwise "default"
          y_label str: will be displayed on the y axis of the plot
          save_path str: if not "" will same the figure
          other args are cosmetic kwargs from matplotlib, see matplotlib documentation

    returns: matplotlib axis
    """

    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    if ri is not None:
        line1, = ax.plot(ts, ri, color=color_i, linewidth=linewidth, marker='', label=label2)
    line2, = ax.plot(ts, re, color=color_e, linewidth=linewidth, marker='', label=label1)
    

    
    if x_ticks is not None:
        ax.set_xticks(x_ticks)
    if x_ticklabels is not None:
        ax.set_xticklabels(x_ticklabels)
    ax.set_xlabel(x_label, fontsize=fontsize, fontname=font, labelpad = 0)
    if t_lim is not None:
        ax.set_xlim([t_lim[0], t_lim[1]])
        # ax.set_xticks([t_lim[0], t_lim[1]])
    
    if r_lim is not None:
        ax.set_ylim([r_lim[0], r_lim[1]])
        ax.set_yticks([r_lim[0], r_lim[1]])
    if y_ticks is not None:
        ax.set_yticks(y_ticks)
    if y_ticklabels is not None:
        ax.set_yticklabels(y_ticklabels)
    ax.set_ylabel(y_label, fontname=font, fontsize=fontsize, labelpad = 0)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_linewidth(axwidth)
    ax.spines['left'].set_linewidth(axwidth)
    ax.tick_params(width=axwidth, labelsize=fontsize, length=2*axwidth)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)
    for tick in ax.get_yticklabels():
        tick.set_fontname(font)

    if ri is not None:
        ax.legend(handles=[line2, line1], loc='upper left', bbox_to_anchor=bbox_to_anchor, fontsize=fontsize, ncol=2, frameon=False,
                 borderpad=0, labelspacing=0.1, handlelength=0.5, columnspacing=columnspacing, handletextpad=0.5, borderaxespad=0.6)
    plt.show()
    return()

def get_prate(sts_AurynBinarySpikeFile=None, t_start=0, t_end=1, dt=1, n_neurons=4096):
    ts = np.arange(t_start, t_end, step=dt)
    prate_exc = np.zeros(len(ts))
    for i in range(len(ts)):
        prate_exc[i] = np.sum(sts_AurynBinarySpikeFile.get_spike_counts(t_start=ts[i], t_stop=ts[i]+dt))
    prate_exc = prate_exc/n_neurons/dt
    return(ts, prate_exc)

def get_rstim_1test(sts_AurynBinarySpikeFile=None, test_start=None, lags_stim=None, l_stim_on=None, n_neurons=4096):
    r_stim = np.zeros(7)
    for i in range(7):
        r_stim[i] = np.sum(sts_AurynBinarySpikeFile.get_spike_counts(t_start=test_start+lags_stim[i], t_stop=test_start+lags_stim[i]+l_stim_on))
    return(r_stim/n_neurons/l_stim_on)

def get_rstim_Alltest(sts_AurynBinarySpikeFile=None, test_starts=None, lags_stim=None, l_stim_on=None, n_neurons=4096):
    r_stim = np.zeros((len(test_starts),7))
    for i in range(len(test_starts)):
        r_stim[i] = get_rstim_1test(sts_AurynBinarySpikeFile=sts_AurynBinarySpikeFile, test_start=test_starts[i], lags_stim=lags_stim, l_stim_on=l_stim_on, n_neurons=n_neurons)
    return(r_stim)

def get_stdstim_1test(sts_AurynBinarySpikeFile=None, test_start=None, lags_stim=None, l_stim_on=None, n_neurons=4096):
    std_stim = np.zeros(7)
    for i in range(7):
        std_stim[i] = np.std(sts_AurynBinarySpikeFile.get_spike_counts(t_start=test_start+lags_stim[i], t_stop=test_start+lags_stim[i]+l_stim_on))
    return(std_stim)

def get_stdstim_Alltest(sts_AurynBinarySpikeFile=None, test_starts=None, lags_stim=None, l_stim_on=None, n_neurons=4096):
    std_stim = np.zeros((len(test_starts),7))
    for i in range(len(test_starts)):
        std_stim[i] = get_stdstim_1test(sts_AurynBinarySpikeFile=sts_AurynBinarySpikeFile, test_start=test_starts[i], lags_stim=lags_stim, l_stim_on=l_stim_on, n_neurons=n_neurons)
    return(std_stim)

def plot_pop_rates(r_list, ts_list, labels_list, colors_list=None,
                   t_lim=None, r_lim=None, split_ratio=0.9, zorder_list=None, alpha_list=None, linestyle_list=None,
                   t_stop_plot=None, t_resume_plot=None, ncol=2, labelspacing=0.1, handlelength=0.5, 
                   handletextpad=0.5, borderaxespad=0.6, x_milestones=None, linewidth_milestones=1.5, alpha_milestone=1,
                   zorder_milestone=1,
                   x_label=None, y_label=r'$r_{pop} \; (Hz)$',
                   linewidth=3, axwidth=3, fontsize=20, figsize=(7, 2.5),
                   font="DejaVu Sans", bbox_to_anchor=(1, 0.8), columnspacing=1,
                   x_ticks=None, x_ticklabels=None, y_ticks=None, y_ticklabels=None, 
                   dpi=600):

    num_lines = len(r_list)
    if colors_list is None:
        # Automatically assign colors from matplotlib default color cycle
        colors_list = plt.cm.tab10.colors[:num_lines]
    if alpha_list is None:
        alpha_list = [1 for i in range(num_lines)]
    if linestyle_list is None:
        linestyle_list = ['-' for i in range(num_lines)]

    if zorder_list is None:
        zorder_list = [1 for i in range(num_lines)]

    left_ratio = split_ratio
    right_ratio = 1 - split_ratio

    if t_stop_plot is not None and t_resume_plot is not None:
        fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, figsize=figsize, dpi=dpi,
                                       gridspec_kw={'width_ratios': [left_ratio, right_ratio], 'wspace': 0.05})

        for i, t, r, label, color in zip([j for j in range(num_lines)], ts_list, r_list, labels_list, colors_list):
            # ax1.plot(t[t <= t_stop_plot], r[t <= t_stop_plot], linestyle=linestyle_list[i], alpha=alpha_list[i], color=color, linewidth=linewidth, label=label, zorder=zorder_list[i])
            # ax2.plot(t[t >= t_resume_plot], r[t >= t_resume_plot], linestyle=linestyle_list[i], alpha=alpha_list[i], color=color, linewidth=linewidth, zorder=zorder_list[i])
            ax1.plot(t, r, linestyle=linestyle_list[i], alpha=alpha_list[i], color=color, linewidth=linewidth, label=label, zorder=zorder_list[i])
            ax2.plot(t, r, linestyle=linestyle_list[i], alpha=alpha_list[i], color=color, linewidth=linewidth, zorder=zorder_list[i])

        # Add break marks
        d = .03
        kwargs = dict(transform=ax2.transAxes, color='k', clip_on=False)
        ax2.plot((-d-0.01, +d-0.01), (-d, +d), **kwargs)
        ax2.plot((-d -0.2, +d -0.2), (-d, +d), **kwargs)

        ax1.spines['top'].set_visible(False)
        ax1.spines['right'].set_visible(False)
        ax1.spines['bottom'].set_linewidth(axwidth)
        ax1.spines['left'].set_linewidth(axwidth)
        ax1.tick_params(width=axwidth, labelsize=fontsize, length=2*axwidth)
        ax2.spines['top'].set_visible(False)
        ax2.spines['right'].set_visible(False)
        ax2.spines['bottom'].set_linewidth(axwidth)
        ax2.spines['left'].set_visible(False)
        ax2.tick_params(axis='x', width=axwidth, labelsize=fontsize, length=2*axwidth)
        ax2.tick_params(axis='y', width=0, labelsize=0, length=0)
        for tick in ax1.get_yticklabels():
            tick.set_fontname(font)
        for tick in ax1.get_xticklabels():
            tick.set_fontname(font)
        for tick in ax2.get_xticklabels():
            tick.set_fontname(font)

        ax1.set_ylabel(y_label, fontname=font, fontsize=fontsize)
        if x_label:
            ax1.set_xlabel(x_label, fontname=font, fontsize=fontsize)

        if x_milestones is not None:
            for x in x_milestones:
                ax1.axvline(x=x, ymin=0, ymax=1, color="black", linestyle=(0, (3, 1)),
                           linewidth=linewidth_milestones,alpha=alpha_milestone, zorder=zorder_milestone)


        if y_ticks is not None:
            ax1.set_yticks(y_ticks)
            ax2.set_yticks(y_ticks)
        if r_lim:
            ax1.set_ylim(r_lim)
            ax2.set_ylim(r_lim)
        if y_ticklabels is not None:
            ax1.set_yticklabels(y_ticklabels)
            ax2.set_yticklabels(y_ticklabels)
        if x_ticks is not None:
            ax1.set_xticks([x for x in x_ticks if x <= t_stop_plot])
            ax2.set_xticks([x for x in x_ticks if x >= t_resume_plot])
        if x_ticklabels is not None:
            ax1.set_xticklabels([label for x, label in zip(x_ticks, x_ticklabels) if x <= t_stop_plot])
            ax2.set_xticklabels([label for x, label in zip(x_ticks, x_ticklabels) if x >= t_resume_plot])
        ax1.set_xlim([t_lim[0], t_stop_plot])
        ax2.set_xlim([t_resume_plot, t_lim[1]])

        fig.legend(loc='upper left', bbox_to_anchor=bbox_to_anchor, fontsize=fontsize, ncol=ncol, frameon=False,
                   borderpad=0, labelspacing=labelspacing, handlelength=handlelength, columnspacing=columnspacing, 
                   handletextpad=handletextpad, borderaxespad=borderaxespad)
    else:
        fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
        for r, label, color in zip(r_list, labels_list, colors_list):
            ax.plot(ts, r, color=color, linewidth=linewidth, label=label)

        ax.set_xlabel(x_label, fontsize=fontsize, fontname=font)
        ax.set_ylabel(y_label, fontsize=fontsize, fontname=font)
        if t_lim is not None:
            ax.set_xlim(t_lim)
        if r_lim is not None:
            ax.set_ylim(r_lim)
        if y_ticks is not None:
            ax.set_yticks(y_ticks)
        if y_ticklabels is not None:
            ax.set_yticklabels(y_ticklabels)
        if x_ticks is not None:
            ax.set_xticks(x_ticks)
        if x_ticklabels is not None:
            ax.set_xticklabels(x_ticklabels)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_linewidth(axwidth)
        ax.spines['left'].set_linewidth(axwidth)
        ax.tick_params(width=axwidth, labelsize=fontsize, length=2*axwidth)
        for tick in ax.get_yticklabels():
            tick.set_fontname(font)
        for tick in ax.get_xticklabels():
            tick.set_fontname(font)

        ax.legend(loc='upper left', bbox_to_anchor=bbox_to_anchor, fontsize=fontsize, ncol=2, frameon=False,
                  borderpad=0, labelspacing=0.1, handlelength=0.5, columnspacing=columnspacing, 
                  handletextpad=0.5, borderaxespad=0.6)

    plt.show()

def get_truncated_colormap(cmap, bot, up, mean):
    # make a colormap between bot and up such that the middle in the colormap is at mean and not at (up-bot)/2
    if up - mean > mean - bot: # mean is closer to bottom, we need to truncate the bottom half of the colormap
        maxval = 1
        minval = 0.5 - (mean - bot)/(up - mean)/2
    else:
        minval = 0
        maxval = 0.5 + (mean - bot)/(up - mean)/2
    return truncate_colormap(cmap, minval=minval, maxval=maxval)