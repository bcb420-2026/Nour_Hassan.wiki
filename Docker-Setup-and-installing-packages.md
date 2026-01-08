# Docker Setup 

I'm using an M3 chip Mac, so I used the command: 

         ```
         docker pull risserlin/bcb420-base-image:winter2026-arm64 *used to pull the image 

         ```

# running the container:

         ```
         docker run -e PASSWORD=changeit \
                -v "$(pwd)":/home/rstudio/projects \
                -p 8787:8787 \ 
                risserlin/bcb420-base-image:winter2026-arm64
         ```

# Adding packages to the image:

1. Create Dockerfile (plain text file) 
* Note that for each package, make the command the way it would be installed via Rstudio

2. Build a container 

        ```
        docker build -f Dockerfile.nour.bcb420 -t nour/bcb420-custom .

        ```
3. running container

        ```
        docker run -e PASSWORD=changeit \
           -v "$(pwd)":/home/rstudio/projects \
           -p 8787:8787 \
           nour/bcb420-custom

        ```




         
