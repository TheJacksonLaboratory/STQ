import json
import tifffile
import zarr
import numpy as np
import argparse

if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument("--fileslide", type=str, required=True, help="")
    parser.add_argument("--roifile", type=str, required=True, help="")
    parser.add_argument('--wholeside', default=False, action=argparse.BooleanOptionalAction, help="")
    parser.add_argument('--sizefile', type=str, default="size.txt", help="")
    parser.add_argument('--outfile', type=str, default="outfile.tiff", help="")
    parser.add_argument('--extract', type=str, default="False", help="")
    args = parser.parse_args()

    fileslide = args.fileslide.replace("\\", "")
    
    with tifffile.TiffFile(fileslide) as imgh:
        dims0 = imgh.pages[0].tags[256].value, imgh.pages[0].tags[257].value
        print(dims0)
    
    with open(args.roifile, 'r') as tempfile:
        info = json.load(tempfile)
    
    icoords = int(dims0[0] * info['0']['location']), int(dims0[1] * info['1']['location'])
    size = int(dims0[0] * info['0']['size']), int(dims0[1] * info['1']['size'])
    print(dims0, '\t', icoords, '\t', size)
    
    if args.wholeside:
        sizegp = round(dims0[0] * dims0[1] / 10**6)
    else:
        sizegp = round(size[0] * size[1] / 10**6)

    with open(args.sizefile, 'w') as tempfile:
        tempfile.write(str(sizegp))
    
    if args.extract=="True":
        print('Extracting ROI image')
        try:
            with tifffile.TiffFile(fileslide) as tif:
                store = tif.aszarr(key=0)
                z = zarr.open(store, mode='r')
                if z.shape[0] <= 4:
                    img = z[:, icoords[1]:icoords[1]+size[1],icoords[0]:icoords[0]+size[0]]
                    img = np.moveaxis(img, 0, -1)
                else:
                    img = z[icoords[1]:icoords[1]+size[1],icoords[0]:icoords[0]+size[0],:]
        except Exception as e:
            print(e)
            img = tifffile.imread(fileslide)
            if img.shape[0] <= 4:
                img = np.moveaxis(img, 0, -1)
            img = img[icoords[1]:icoords[1]+size[1],icoords[0]:icoords[0]+size[0],:]
        tifffile.imwrite(args.outfile, img, bigtiff=True)

    exit(0)
    