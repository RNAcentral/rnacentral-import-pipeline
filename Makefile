image=rnacentral/rnacentral-import-pipeline
pytag=py$(subst .,,$(shell cat .python-version))
tag=$(pytag)-latest
sif=$(tag).sif
docker=$(image):$(tag)

# A rebuild hard-links target/release to the file already in bin, which mv refuses
rust:
	cargo build --release
	rm -f bin/json2fasta && cp target/release/json2fasta bin
	rm -f bin/split-ena && cp target/release/split-ena bin
	rm -f bin/search-export && cp target/release/search-export bin
	rm -f bin/ftp-export && cp target/release/ftp-export bin


clean:
	rm bin/json2fasta
	rm bin/split-ena
	rm bin/search-export
	rm bin/ftp-export
	cargo clean

docker: Dockerfile
	docker buildx build -t "$(docker)" --platform linux/amd64 --build-arg PYTHON_VERSION=$$(cat .python-version)-trixie --build-arg RUST_VERSION=$(pytag)-latest .

shell: docker
	docker run -v `pwd`:/rna/import-pipeline -i -t "$(docker)"

publish: docker
	docker push "$(docker)"

.PHONY: docker publish clean env rust
