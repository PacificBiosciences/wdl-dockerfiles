FROM quay.io/pacbio/pb_wdl_base@sha256:03cb3c01937eccc907f8ad71c87b258581504572205fe3f31a657e318f3564ae

ARG IMAGE_NAME
ARG IMAGE_TAG
ARG IMAGE_DESCRIPTION
ARG IMAGE_VENDOR
ARG IMAGE_URL
ARG IMAGE_MAINTAINER

LABEL org.opencontainers.image.title="${IMAGE_NAME}" \
	org.opencontainers.image.description="${IMAGE_DESCRIPTION}" \
	org.opencontainers.image.authors="${IMAGE_MAINTAINER}" \
	org.opencontainers.image.vendor="${IMAGE_VENDOR}" \
	org.opencontainers.image.url="${IMAGE_URL}" \
	org.opencontainers.image.version="${IMAGE_TAG}"

ARG PBLAB_VERSION
ARG PBLAB_SHA256
RUN wget https://github.com/PacificBiosciences/pblab/releases/download/${PBLAB_VERSION}/pblab-${PBLAB_VERSION}-linux-x86_64.tar.xz \
	&& echo "${PBLAB_SHA256}  pblab-${PBLAB_VERSION}-linux-x86_64.tar.xz" | sha256sum -c \
	&& tar --no-same-owner -xJf pblab-${PBLAB_VERSION}-linux-x86_64.tar.xz --directory /opt \
	&& rm pblab-${PBLAB_VERSION}-linux-x86_64.tar.xz \
	&& cd /opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin \
	&& sha256sum -c ../SHA256SUMS \
	&& ln -s \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbalign \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbhifiasm \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbdv \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbhappy \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbtruvari \
		/opt/pblab-${PBLAB_VERSION}-linux-x86_64/bin/pbsamoa \
		/usr/local/bin/

RUN pbalign --version \
	&& pbhifiasm --version \
	&& pbdv --version \
	&& pbhappy --version \
	&& pbtruvari --version \
	&& pbsamoa --version
