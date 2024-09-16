

input_dir = "./output/plots"
pdfs = list.files(input_dir, pattern = ".pdf",full.names = TRUE)

library(magick)

for (pdf in pdfs){
  img = magick::image_read(pdf,density = 300)
  new_name = stringr::str_replace(pdf, ".pdf", ".png")
  magick::image_write(img, path = new_name, density = 300,format = "png",)
}

input_dir = "./output/plots/cellhashR"
pdfs = list.files(input_dir, pattern = ".pdf",full.names = TRUE)

library(magick)

for (pdf in pdfs){
  img = magick::image_read(pdf,density = 300)
  new_name = stringr::str_replace(pdf, ".pdf", ".png")
  magick::image_write(img, path = new_name, density = 300,format = "png",)
}
