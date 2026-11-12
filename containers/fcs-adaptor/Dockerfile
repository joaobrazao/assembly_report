# ncbi/fcs-adaptor is distroless and has no bash. Nextflow runs every task through
# /bin/bash inside the container whenever the project has a bin/ directory (to add it to
# PATH) or a trace/report is requested. busybox's ash is provided as /bin/bash.
# Build: docker build -t appgenomics/fcs-adaptor:0.5.5 containers/fcs-adaptor
FROM ncbi/fcs-adaptor:0.5.5
RUN ["/busybox/cp", "/bin/sh", "/bin/bash"]
