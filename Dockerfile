FROM alpine:3.20 AS data
RUN apk add --no-cache curl
WORKDIR /data
RUN curl -fsSL --retry 5 --retry-delay 5 -A "Mozilla/5.0 (compatible; docker-build)" \
      -o goa_human.gaf.gz https://current.geneontology.org/annotations/goa_human.gaf.gz \
 && curl -fsSL --retry 5 --retry-delay 5 -A "Mozilla/5.0 (compatible; docker-build)" \
      -o go.json https://purl.obolibrary.org/obo/go.json \
 && gzip -t goa_human.gaf.gz \
 && sha256sum goa_human.gaf.gz go.json

RUN curl -fsSL --retry 5 --retry-delay 5 -A "Mozilla/5.0 (compatible; docker-build)" \
      -o gencc.tsv 'https://thegencc.org/download/action/submissions-export-tsv?format=new' \
 && head -n 1 gencc.tsv | grep -q 'gene_symbol.*disease_title.*classification_title.*moi_title' \
 && sha256sum gencc.tsv

RUN curl -fsSL --retry 5 --retry-delay 5 \
      -o humap3_complex_pairs_20240929.pairsWprob \
      https://humap3.proteincomplexes.org/static/downloads/humap3/humap3_complex_pairs_20240929.pairsWprob \
 && echo "e7929e799b0e2257f13f632195583d7044b5e4dd610bd6901deeb09e29921372  humap3_complex_pairs_20240929.pairsWprob" | sha256sum -c -

RUN curl -fsSL --retry 5 --retry-delay 5 \
      -o corum_human_5.3.tsv \
      'https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file?file_id=human&file_format=txt' \
 && echo "5e40556eb59bb767f3396ba8c080f64c777903ffca9102345fdc35662a2e0282  corum_human_5.3.tsv" | sha256sum -c -

FROM python:3.10.11-slim

WORKDIR /app

RUN pip install --no-cache-dir \
    numpy==2.2.6 \
    networkx==3.4.2 \
    tomli==2.2.1 \
    pandas==2.2.3 \
    requests==2.32.3 \
    scipy==1.15.1 \
    openpyxl==3.1.5 \
    matplotlib==3.10.0

COPY . .
COPY --from=data /data /app/data

RUN printf '%s\n' '#!/bin/sh' 'exec python /app/run_vase_ui.py "$@"' \
      > /usr/local/bin/vase_ui \
 && chmod +x /usr/local/bin/vase_ui

ENTRYPOINT ["vase_ui"]
