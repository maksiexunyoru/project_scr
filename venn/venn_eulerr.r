library(eulerr)

# read the data
data <- read.delim("/home/wanghj/project_scr/venn/demo.txt", header = TRUE)

# convert the data to vectors and ensure the elements are unique
vec1 <- na.omit(unique(as.vector(data$PH3.500ppm.up)))
vec2 <- na.omit(unique(as.vector(data$PH3.500ppm.down)))
vec3 <- na.omit(unique(as.vector(data$H.1h40min.up)))
vec4 <- na.omit(unique(as.vector(data$H.1h40min.down)))
vec5 <- na.omit(unique(as.vector(data$P.H.1h40min.up)))
vec6 <- na.omit(unique(as.vector(data$P.H.1h40min.down)))

# create a list of vectors
list_data <- list("PH3-500ppm up" = vec1, "PH3-500ppm down" = vec2, "H-1h40min up" = vec3, "H-1h40min down" = vec4, "P+H-1h40min up" = vec5, "P+H-1h40min down" = vec6)

# define the euler diagram
euler.plot <- euler(
    list_data,
    fill = c("red", "green", "blue", "yellow", "purple", "pink"),
    shape = "ellipse",
    alpha = 0.50,
    quantities = TRUE,
    counts = TRUE,
    labels = c("PH3-500ppm up", "PH3-500ppm down", "H-1h40min up", "H-1h40min down", "P+H-1h40min up", "P+H-1h40min down"),
    fontface = "bold",
    main = "Euler Diagram"
)

# save the euler diagram as a PDF file
pdf("/home/wanghj/project_scr/venn/demo_euler.pdf", h = 10, w = 10)
plot(euler.plot)
dev.off()

# save the euler diagram as a PNG file
png("/home/wanghj/project_scr/venn/demo_euler.png", h = 3000, w = 3000, res = 300)
plot(euler.plot)
dev.off()
