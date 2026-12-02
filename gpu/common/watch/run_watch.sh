#!/bin/bash
# Launches ckpt_watch.py (start_watcher in aurora/eo-bundle-lib.sh or arco/eo-arco-lib.sh) with ffmpeg on the path for the watcher only.
F=${FFMPEG_DIR:-/opt/aurora/26.181.0/spack/unified/1.1.1/install/linux-x86_64/ffmpeg-7.1-zam6h5z}
export PATH=$F/bin:$PATH LD_LIBRARY_PATH=$F/lib:$LD_LIBRARY_PATH
# A crashing pvbatch dumped a 75 GB core into $HOME once: never again.
ulimit -c 0
exec /usr/bin/python3 "$(dirname "$0")/ckpt_watch.py" "$@"
