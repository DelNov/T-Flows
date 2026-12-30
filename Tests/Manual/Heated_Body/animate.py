#-------------------------------------------------------------------------------
#  Animation of the thermal vortex street behind the two bodies
#
#  Usage (ParaView's Python, offscreen):
#    pvpython --force-offscreen-rendering animate.py Anim_cylinder Anim_wavy
#
#  Renders temperature in each results directory to PNG frames and stacks
#  them, smooth cylinder on top and wavy cylinder below, into
#  Animation/frame_????.png and Animation/vortex_street.gif.
#-------------------------------------------------------------------------------
import glob, os, re, sys
from paraview.simple import *
from PIL import Image, ImageDraw, ImageFont

W, H = 1600, 520           # size of one panel in pixels
X0, X1 = -1.5, 14.5        # shown part of the domain in x (y follows)
DT = 0.004                 # time step from the control file
LABELS = {'cylinder': 'Glatki cilindar', 'wavy': 'Valoviti cilindar'}

out = 'Animation'
os.makedirs(out, exist_ok=True)

def frames_of(run_dir):
  files = glob.glob(os.path.join(run_dir, '*-ts??????.pvtu'))
  files = [f for f in files if '-bnd-' not in f and not f.endswith('ts000000.pvtu')]
  return sorted(files)

def render(files, prefix):
  view = CreateRenderView()
  view.ViewSize = [W, H]
  view.OrientationAxesVisibility = 0
  view.UseColorPaletteForBackground = 0
  view.Background = [1, 1, 1]
  reader = XMLPartitionedUnstructuredGridReader(FileName=[files[0]])
  disp = Show(reader, view)
  ColorBy(disp, ('CELLS', 'Temperature [K]'))
  lut = GetColorTransferFunction('Temperature [K]')
  lut.ApplyPreset('Inferno (matplotlib)', True)
  lut.RescaleTransferFunction(0.0, 0.5)
  lut.AutomaticRescaleRangeMode = 'Never'
  disp.SetScalarBarVisibility(view, False)
  xc = 0.5 * (X0 + X1)
  view.CameraParallelProjection = 1
  Render(view)
  for i, f in enumerate(files):
    reader.FileName = [f]
    view.CameraPosition = [xc, 0, 50]
    view.CameraFocalPoint = [xc, 0, 0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = 0.5 * (X1 - X0) * H / W
    Render(view)
    SaveScreenshot('%s_%04d.png' % (prefix, i), view, ImageResolution=[W, H])
  Delete(reader)
  return len(files)

runs = sys.argv[1:] if len(sys.argv) > 1 else ['Anim_cylinder', 'Anim_wavy']
names, n_frames, steps = [], None, None
for r in runs:
  files = frames_of(r)
  name = re.search(r'([a-z]+)-ts', os.path.basename(files[0])).group(1)
  names.append(name)
  n = render(files, os.path.join(out, name))
  n_frames = n if n_frames is None else min(n_frames, n)
  if steps is None:
    steps = [int(re.search(r'ts(\d+)', f).group(1)) for f in files]

# Stack the panels, label them and add the time
try:
  font = ImageFont.truetype('DejaVuSans.ttf', 30)
except OSError:
  font = ImageFont.load_default()
gif = []
for i in range(n_frames):
  frame = Image.new('RGB', (W, H * len(names)), 'white')
  for k, name in enumerate(names):
    panel = Image.open(os.path.join(out, '%s_%04d.png' % (name, i))).convert('RGB')
    frame.paste(panel, (0, k * H))
    draw = ImageDraw.Draw(frame)
    draw.text((20, k * H + 15), LABELS.get(name, name), fill='white', font=font)
  draw.text((W - 330, 15), 't U/D = %.1f' % (steps[i] * DT), fill='white', font=font)
  draw.text((20, H * len(names) - 45),
            'Temperatura (crno T = T∞, žuto T ≥ T∞ + 0.5 ΔT), Re = 100, Pr = 0.71',
            fill='white', font=font)
  frame.save(os.path.join(out, 'frame_%04d.png' % i))
  gif.append(frame.resize((W // 2, H * len(names) // 2), Image.LANCZOS))

gif[0].save(os.path.join(out, 'vortex_street.gif'), save_all=True,
            append_images=gif[1:], duration=60, loop=0, optimize=True)
print('# Frames:', n_frames, ' GIF:', os.path.join(out, 'vortex_street.gif'))
