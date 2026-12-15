#include <cstddef>
#include "itkGDCMImageIO.h"
#include "itkGDCMSeriesFileNames.h"
#include "itkImageFileWriter.h"
#include "itkImageSeriesReader.h"
#include "itkMetaDataObject.h"

#include "itkBinaryBallStructuringElement.h"
#include "itkBinaryDilateImageFilter.h"
#include "itkBinaryErodeImageFilter.h"
#include "itkImageAdaptor.h"
#include "itkImageRegionConstIterator.h"
#include "itkImageRegionIterator.h"
#include "itkRGBPixel.h"

#include "itkMinimumMaximumImageCalculator.h"
#include "itkPolyLineParametricPath.h"
#include "itkPolylineMask2DImageFilter.h"
#include "itkPolylineMask2DScanlineImageFilter.h"
#include "itkSpatialObjectToImageFilter.h"
#include "itkPolygonSpatialObject.h"
#include "itkRGBPixel.h"
#include "itkScalarImageToHistogramGenerator.h"

#include "itkConnectedComponentImageFilter.h"
#include "itkLabelImageToShapeLabelMapFilter.h"
#include "itkLabelShapeKeepNObjectsImageFilter.h"

#include "itkDiscreteGaussianImageFilter.h"

#include "gdcmAnonymizer.h"
#include "gdcmAttribute.h"
#include "gdcmDataSetHelper.h"
#include "gdcmDirectoryHelper.h"
#include "gdcmFileDerivation.h"
#include "gdcmFileExplicitFilter.h"
#include "gdcmGlobal.h"
#include "gdcmImageApplyLookupTable.h"
#include "gdcmImageChangePlanarConfiguration.h"
#include "gdcmImageChangeTransferSyntax.h"
#include "gdcmImageHelper.h"
#include "gdcmImageReader.h"
#include "gdcmImageWriter.h"
#include "gdcmMediaStorage.h"
#include "gdcmReader.h"
#include "gdcmRescaler.h"
#include "gdcmStringFilter.h"
#include "gdcmUIDGenerator.h"
#include "itkConstantPadImageFilter.h"
#include "itkShrinkImageFilter.h"

#include "itkAddImageFilter.h"
#include "itkCastImageFilter.h"
#include "itkDenseFrequencyContainer2.h"
#include "itkHistogramToTextureFeaturesFilter.h"
#include "itkMultiplyImageFilter.h"
#include "itkRegionOfInterestImageFilter.h"
#include "itkScalarImageToCooccurrenceMatrixFilter.h"

#include "itkPasteImageFilter.h"

#include "itkGDCMImageIO.h"

#include "itkMetaDataDictionary.h"
#include "json.hpp"
#include "metaCommand.h"
#include <boost/algorithm/string.hpp>
#include <boost/date_time.hpp>
#include <boost/filesystem.hpp>
#include <boost/uuid/uuid.hpp>
#include <boost/uuid/uuid_io.hpp> 
#include <boost/uuid/name_generator_sha1.hpp>
#include <codecvt>
#include <locale> // wstring_convert
#include <map>
#include <regex>

#include "mytypes.h"
#include "report.h"

using json = nlohmann::json;
using namespace boost::filesystem;

json resultJSON;
bool shiftinplane11;

//
// Generate a uuid for use as fixed id based on an input string
// Example:
//    std::string str_to_hash = SOPInstanceUID + uidFixedFlag + ".4";
//    newFusedSOPInstanceUID = get_new_uuid(str_to_hash);
//
std::string get_new_uuid(const std::string& p_arg) {
  static constexpr boost::uuids::uuid ns_id{}; // †null root, change as necessary
  std::string as_uuid_str = boost::uuids::to_string(boost::uuids::name_generator_sha1{ns_id}(p_arg.data(), p_arg.size()));
  // this is something like abcd-edfg-1234, convert to numeric only
  std::string as_a_numeric = as_uuid_str;
  boost::algorithm::replace_all(as_a_numeric, "-", ".");
  boost::algorithm::replace_all(as_a_numeric, "a", "1");
  boost::algorithm::replace_all(as_a_numeric, "b", "2");
  boost::algorithm::replace_all(as_a_numeric, "c", "3");
  boost::algorithm::replace_all(as_a_numeric, "d", "4");
  boost::algorithm::replace_all(as_a_numeric, "e", "5");
  boost::algorithm::replace_all(as_a_numeric, "f", "6");
  // fix all bad uuids
  boost::algorithm::replace_all(as_a_numeric, ".0", ".7");

  std::string str_hash = std::string("1.3.6.1.4.1.45037") + std::string(".1") + as_a_numeric;
  // restrict to max characters, don't allow a dot as last character
  str_hash = str_hash.substr(0, 64);
  if (str_hash.back() == '.') {
    str_hash.back() = '8';
  }
  return str_hash;
}


// We need to identify for each series if they are a presentation state object and if we can extract some
// contours from them.
struct Polygon {
  std::vector<float> coords;            // the vector of pixel coordinates extracted from presentation state
  std::string extractedFrom;            // geometry extracted from PR needs to be handeled different from geometry that comes from RTSTRUCT
  std::string ReferencedSOPInstanceUID; // the referenced SOP instance UID (identifies the image)
  std::string ReferencedSeriesInstanceUID;
  std::string StudyInstanceUID;
  std::string SeriesInstanceUID;
  std::string UnformattedTextValue;
  std::string Filename; // the name of the DICOM file
  std::string PatientName;
  std::string PatientID;
  std::string ContributionDateTime; // 0018,a002 (when the PR object was list updated)
};

// Keep information for each SOPInstanceUID on what it referrs to (series, orientation, position)
struct SOPInstanceUIDInformation {
  std::string SeriesInstanceUID;
  std::vector<double> ImageOrientationPatient;
  std::vector<double> ImagePositionPatient;
};

using ImageType2D = itk::Image<PixelType, 2>;

void writeSecondaryCapture(ImageType2D::Pointer maskFromPolys, std::string filename, std::string p_out, std::string uidFixedFlag,
                           std::string newFusedSeriesInstanceUID, std::string newFusedSOPInstanceUID, bool verbose, float lowerT, float upperT) {

  typedef itk::ImageFileReader<ImageType2D> ReaderType;
  ReaderType::Pointer r = ReaderType::New();
  r->SetFileName(filename);

  typedef itk::GDCMImageIO ImageIOType;
  ImageIOType::Pointer gdcmImageIO = ImageIOType::New();
  r->SetImageIO(gdcmImageIO);

  try {
    r->Update();
  } catch (itk::ExceptionObject &e) {
    std::cerr << "exception in file reader " << std::endl;
    std::cerr << e.GetDescription() << std::endl;
    std::cerr << e.GetLocation() << std::endl;
    return;
  }

  itk::MetaDataDictionary &dictionarySlice = r->GetOutput()->GetMetaDataDictionary();

  std::string SeriesNumber("");
  std::string studyID("");
  std::string AcquisitionNumber("");
  std::string InstanceNumber("");
  std::string frameOfReferenceUID("");

  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|000d", studyID);
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0011", SeriesNumber);
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0012", AcquisitionNumber);
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0013", InstanceNumber); // keep that number
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0052", frameOfReferenceUID);

  int newSeriesNumber = atoi(SeriesNumber.c_str()) + 1003;

  ImageType2D::Pointer im2change = r->GetOutput();
  ImageType2D::RegionType region;
  region = im2change->GetBufferedRegion();
  ImageType2D::SizeType size = region.GetSize();

  ImageType2D::PixelContainer *container;
  container = im2change->GetPixelContainer();
  container->SetContainerManageMemory(false);
  // unsigned int bla = sizeof(InputImageType::PixelType);
  ImageType2D::PixelType *buffer2 = container->GetBufferPointer();

  gdcm::PixelFormat pf = gdcm::PixelFormat::UINT8;
  pf.SetSamplesPerPixel(3);
  gdcm::SmartPointer<gdcm::Image> simage = new gdcm::Image;
  gdcm::Image &image = *simage;
  image.SetNumberOfDimensions(2);
  // typedef itk::Image<PixelType, 2> ImageType2D;
  ImageType2D::RegionType inRegion = im2change->GetLargestPossibleRegion();
  image.SetDimension(0, static_cast<unsigned int>(inRegion.GetSize()[0]));
  image.SetDimension(1, static_cast<unsigned int>(inRegion.GetSize()[1]));
  // image.SetDimension(2, m_Dimensions[2] );
  image.SetSpacing(0, im2change->GetSpacing()[0]);
  image.SetSpacing(1, im2change->GetSpacing()[1]);

  image.SetPixelFormat(pf);
  gdcm::PhotometricInterpretation pi = gdcm::PhotometricInterpretation::RGB;
  image.SetPhotometricInterpretation(pi);
  image.SetTransferSyntax(gdcm::TransferSyntax::ExplicitVRLittleEndian);
  // copy the DICOM tags over from inputImage to image
  gdcm::DataElement pixeldata(gdcm::Tag(0x7fe0, 0x0010));

  // create a fused volume using im2change and maskFromPolys
  using CPixelType = itk::RGBPixel<unsigned char>;
  using CImageType = itk::Image<CPixelType, 2>;
  using CWriterType = itk::ImageFileWriter<CImageType>;
  CImageType::Pointer fused = CImageType::New();
  CImageType::RegionType fusedRegion = im2change->GetLargestPossibleRegion();
  fused->SetRegions(fusedRegion);
  fused->Allocate();
  fused->FillBuffer(itk::NumericTraits<CPixelType>::Zero);
  fused->SetOrigin(im2change->GetOrigin());
  fused->SetSpacing(im2change->GetSpacing());
  fused->SetDirection(im2change->GetDirection());

  itk::ImageRegionIterator<ImageType2D> fusedLabelIterator(maskFromPolys, fusedRegion);
  itk::ImageRegionIterator<ImageType2D> inputIterator(im2change, fusedRegion);
  itk::ImageRegionIterator<CImageType> fusedIterator(fused, fusedRegion);

  using ImageCalculatorFilterType = itk::MinimumMaximumImageCalculator<ImageType2D>;
  ImageCalculatorFilterType::Pointer imageCalculatorFilter = ImageCalculatorFilterType::New();
  imageCalculatorFilter->SetImage(im2change);
  imageCalculatorFilter->Compute();
  int minGray = imageCalculatorFilter->GetMinimum();
  int maxGray = imageCalculatorFilter->GetMaximum();
  // what are good contrast and brightness values?
  // compute a histogram first
  using HistogramGeneratorType = itk::Statistics::ScalarImageToHistogramGenerator<ImageType2D>;
  HistogramGeneratorType::Pointer histogramGenerator = HistogramGeneratorType::New();
  histogramGenerator->SetInput(im2change);
  int histogramSize = 1024;
  histogramGenerator->SetNumberOfBins(histogramSize);
  histogramGenerator->SetHistogramMin(minGray);
  histogramGenerator->SetHistogramMax(maxGray);
  histogramGenerator->Compute();
  using HistogramType = HistogramGeneratorType::HistogramType;
  const HistogramType *histogram = histogramGenerator->GetOutput();
  // defined in calling function
  //double lowerT = 0.01;
  //double upperT = 0.999;
  double t1 = -1;
  double t2 = -1;
  double sum = 0;
  double total = 0;
  for (unsigned int bin = 0; bin < histogramSize; bin++) {
    total += histogram->GetFrequency(bin, 0);
  }
  for (unsigned int bin = 0; bin < histogramSize; bin++) {
    double f = histogram->GetFrequency(bin, 0) / total;
    sum += f;
    if (t1 == -1 && sum > lowerT) {
      t1 = minGray + (maxGray - minGray) * (bin / (float)histogramSize);
    }
    if (t2 == -1 && sum > upperT) {
      t2 = minGray + (maxGray - minGray) * (bin / (float)histogramSize);
      break;
    }
  }

  std::vector<std::vector<float>> labelColors = {
    {0, 0, 0},       //  0: black (background)
    {1, 0, 0},       //  1: red
    {0, 1, 0},       //  2: green
    {0, 0, 1},       //  3: blue
    {1, 1, 0},       //  4: yellow
    {1, 0, 1},       //  5: magenta
    {0, 1, 1},       //  6: cyan
    {1, 0.5f, 0},    //  7: orange
    {0.5f, 0, 0.5f}, //  8: purple
    {0.5f, 0.5f, 0}, //  9: olive
  };

  // do this in two steps, first compute three label color channels, smooth them and alpha-blend last
  typedef float FPixelType;
  // typedef itk::Image<FPixelType, 2> FloatImageType;
  using FloatImageType = itk::Image<FPixelType, 2>;
  FloatImageType::Pointer red_channel = FloatImageType::New();
  FloatImageType::Pointer green_channel = FloatImageType::New();
  FloatImageType::Pointer blue_channel = FloatImageType::New();
  fusedRegion = im2change->GetLargestPossibleRegion();
  red_channel->SetRegions(fusedRegion);
  red_channel->Allocate();
  red_channel->FillBuffer(itk::NumericTraits<FPixelType>::Zero);
  red_channel->SetOrigin(im2change->GetOrigin());
  red_channel->SetSpacing(im2change->GetSpacing());
  red_channel->SetDirection(im2change->GetDirection());
  green_channel->SetRegions(fusedRegion);
  green_channel->Allocate();
  green_channel->FillBuffer(itk::NumericTraits<FPixelType>::Zero);
  green_channel->SetOrigin(im2change->GetOrigin());
  green_channel->SetSpacing(im2change->GetSpacing());
  green_channel->SetDirection(im2change->GetDirection());
  blue_channel->SetRegions(fusedRegion);
  blue_channel->Allocate();
  blue_channel->FillBuffer(itk::NumericTraits<FPixelType>::Zero);
  blue_channel->SetOrigin(im2change->GetOrigin());
  blue_channel->SetSpacing(im2change->GetSpacing());
  blue_channel->SetDirection(im2change->GetDirection());
  itk::ImageRegionIterator<FloatImageType> redIterator(red_channel, fusedRegion);
  itk::ImageRegionIterator<FloatImageType> greenIterator(green_channel, fusedRegion);
  itk::ImageRegionIterator<FloatImageType> blueIterator(blue_channel, fusedRegion);

  fusedLabelIterator.GoToBegin();
  redIterator.GoToBegin();
  greenIterator.GoToBegin();
  blueIterator.GoToBegin();
  while (!fusedLabelIterator.IsAtEnd() && !redIterator.IsAtEnd() && !greenIterator.IsAtEnd() && !blueIterator.IsAtEnd()) {
    // this will crash with many labels (more than in our const array)
    int color_idx = fusedLabelIterator.Get();
    if (color_idx < 0) // prevent negative values from generating wrong indices
      color_idx = 1;
    if (color_idx > labelColors.size()-1) {
      color_idx -= labelColors.size() - 1;
      color_idx = 1 + (color_idx % (labelColors.size()-1));
    }
    redIterator.Set(labelColors[color_idx][0]); // values are 0..1
    greenIterator.Set(labelColors[color_idx][1]);
    blueIterator.Set(labelColors[color_idx][2]);
    ++redIterator;
    ++greenIterator;
    ++blueIterator;
    ++fusedLabelIterator;
  }

  // now smooth with Gaussian (each channel independently)
  using GFilterType = itk::DiscreteGaussianImageFilter<FloatImageType, FloatImageType>;
  auto gaussFilterR = GFilterType::New();
  gaussFilterR->SetInput(red_channel);
  // gaussFilterR->SetMaximumKernelWidth(3);
  gaussFilterR->SetVariance(1.5f);
  gaussFilterR->Update();
  FloatImageType::Pointer smoothRed = gaussFilterR->GetOutput();

  auto gaussFilterG = GFilterType::New();
  gaussFilterG->SetInput(green_channel);
  // gaussFilterG->SetMaximumKernelWidth(3);
  gaussFilterG->SetVariance(1.5f);
  gaussFilterG->Update();
  FloatImageType::Pointer smoothGreen = gaussFilterG->GetOutput();

  auto gaussFilterB = GFilterType::New();
  gaussFilterB->SetInput(blue_channel);
  // gaussFilterB->SetMaximumKernelWidth(3);
  gaussFilterB->SetVariance(1.5f);
  gaussFilterB->Update();
  FloatImageType::Pointer smoothBlue = gaussFilterB->GetOutput();

  itk::ImageRegionIterator<FloatImageType> redSIterator(smoothRed, fusedRegion);
  itk::ImageRegionIterator<FloatImageType> greenSIterator(smoothGreen, fusedRegion);
  itk::ImageRegionIterator<FloatImageType> blueSIterator(smoothBlue, fusedRegion);

  // now use the smaoothed color channels (clamp them between 0 and 1)
  inputIterator.GoToBegin();
  fusedIterator.GoToBegin();
  redSIterator.GoToBegin();
  greenSIterator.GoToBegin();
  blueSIterator.GoToBegin();
  float f = 0.7;
  float red, green, blue;
  while (!inputIterator.IsAtEnd() && !fusedIterator.IsAtEnd() && !redSIterator.IsAtEnd() && !greenSIterator.IsAtEnd() && !blueSIterator.IsAtEnd()) {
    float scaledP = ((float) inputIterator.Get() - t1) / (t2 - t1);
    CPixelType value = fusedIterator.Value();

    red = redSIterator.Get();
    green = greenSIterator.Get();
    blue = blueSIterator.Get();

    // alpha blend
    red = f * scaledP + red * (1 - f);
    green = f * scaledP + green * (1 - f);
    blue = f * scaledP + blue * (1 - f);

    red = std::min<float>(1, std::max<float>(0, red));
    green = std::min<float>(1, std::max<float>(0, green));
    blue = std::min<float>(1, std::max<float>(0, blue));

    value.SetRed((int)(red * 255));
    value.SetGreen((int)(green * 255));
    value.SetBlue((int)(blue * 255));
    fusedIterator.Set(value);

    ++inputIterator; 
    ++fusedIterator;
    ++redSIterator;
    ++greenSIterator;
    ++blueSIterator;    
  }

  //float f = 0.6;
  /*float alphaB = 0.75;
  fusedLabelIterator.GoToBegin();
  fusedIterator.GoToBegin();
  inputIterator.GoToBegin();
  while (!fusedLabelIterator.IsAtEnd() && !fusedIterator.IsAtEnd() && !inputIterator.IsAtEnd()) {
    // is this a copy of do we really write the color here?
    CPixelType value = fusedIterator.Value();
    float scaledP = (inputIterator.Get() - t1) / (t2 - t1);
    float red = scaledP;
    float blue = scaledP;
    float green = scaledP;
    // if (fusedLabelIterator.Get() > 0) {
    red = f * scaledP + labelColors[fusedLabelIterator.Get()][0] * alphaB * (1 - f);
    green = f * scaledP + labelColors[fusedLabelIterator.Get()][1] * alphaB * (1 - f);
    blue = f * scaledP + labelColors[fusedLabelIterator.Get()][2] * alphaB * (1 - f);
    //}

    red = std::min<float>(1, std::max<float>(0, red));
    green = std::min<float>(1, std::max<float>(0, green));
    blue = std::min<float>(1, std::max<float>(0, blue));
    // fprintf(stdout, "red: %f, green: %f, blue: %f\n", red, green, blue);

    value.SetRed((int)(red * 255));
    value.SetGreen((int)(green * 255));
    value.SetBlue((int)(blue * 255));
    fusedIterator.Set(value);

    ++fusedIterator;
    ++fusedLabelIterator;
    ++inputIterator;
  } */

  // now change the DICOM tags for the series and save it again
  // itk::MetaDataDictionary &dictionarySlice = r->GetOutput()->GetMetaDataDictionary();
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|000d", studyID);
  //  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|000E", newFusedSeriesInstanceUID); // provided in call to this function
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|0011", std::to_string(newSeriesNumber));
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|0012", AcquisitionNumber);
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|0013", InstanceNumber);
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|0052", frameOfReferenceUID); // apply
  itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|0018", newFusedSOPInstanceUID);

  // get Pixel buffer from fused
  CImageType::Pointer fusedNImage = fused;
  CImageType::PixelContainer *container22 = fusedNImage->GetPixelContainer();
  CImageType::PixelType *buffer22 = container22->GetBufferPointer();

  // now copy all the DICOM tags over
  using DictionaryType = itk::MetaDataDictionary;
  const DictionaryType &dictionaryIn = gdcmImageIO->GetMetaDataDictionary();
  using MetaDataStringType = itk::MetaDataObject<std::string>;
  auto itr = dictionaryIn.Begin();
  auto end = dictionaryIn.End();

  std::string imagePositionPatient; // we might be able to get them this way, but can we set them?
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0032", imagePositionPatient);
  // perhaps we have to use the parsed values to write them again further down?
  double origin3D[3];
  if (sscanf(imagePositionPatient.c_str(), "%lf\\%lf\\%lf", &(origin3D[0]), &(origin3D[1]), &(origin3D[2])) != 3) {
    origin3D[0] = origin3D[1] = origin3D[2] = 0;
  }
  // fprintf(stdout, "image position patient field: %lf, %lf, %lf\n", origin3D[0], origin3D[1], origin3D[2]);

  std::string imageOrientation;
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0037", imageOrientation);
  double imageOrientationField[6];
  if (sscanf(imageOrientation.c_str(), "%lf\\%lf\\%lf\\%lf\\%lf\\%lf", &(imageOrientationField[0]), &(imageOrientationField[1]), &(imageOrientationField[2]),
         &(imageOrientationField[3]), &(imageOrientationField[4]), &(imageOrientationField[5])) != 6) {
          imageOrientationField[0] = imageOrientationField[1] = imageOrientationField[2] = 0;
          imageOrientationField[3] = imageOrientationField[4] = imageOrientationField[5] = 0;
  }
  // fprintf(stdout, "image orientation field: %lf, %lf, %lf, %lf, %lf, %lf\n", imageOrientationField[0], imageOrientationField[1],
  //        imageOrientationField[2], imageOrientationField[3], imageOrientationField[4], imageOrientationField[5]);

  std::string sliceThicknessString;
  double sliceThickness = 0.0;
  itk::ExposeMetaData<std::string>(dictionarySlice, "0018|0050", sliceThicknessString);
  if (sscanf(sliceThicknessString.c_str(), "%lf", &sliceThickness) != 1) {
    sliceThickness = 1.0f;
  }

  std::string imageInstanceString;
  int imageInstance = 0;
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0013", imageInstanceString);
  sscanf(imageInstanceString.c_str(), "%d", &imageInstance);
  // fprintf(stdout, "FOUND INSTANCE: %d\n", imageInstance); // start counting with 0 when we use this value to pick the slice

  std::string sliceLocationString;
  float sliceLocation = 0.0f;
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|1041", sliceLocationString);
  sscanf(sliceLocationString.c_str(), "%f", &sliceLocation);

  std::string imageAcquisitionString;
  int acquisitionNumber = 0;
  itk::ExposeMetaData<std::string>(dictionarySlice, "0020|0012", imageAcquisitionString);
  sscanf(imageAcquisitionString.c_str(), "%d", &acquisitionNumber);

  // go into slice by applying offset
  // here the problem is that slices can be in a different order from the number in sliceNames
  // we should therefore use an i that corresponds to the image instance number - not the slice name
  // sort order
  uint32_t len = inRegion.GetSize()[0] * inRegion.GetSize()[1] * 3 * sizeof(unsigned char);
  pixeldata.SetByteValue((char *)(((unsigned char *)buffer22)), len);
  image.SetDataElement(pixeldata);

  // create an image (see
  // http://gdcm.sourceforge.net/html/GenFakeImage_8cxx-example.html#_a1)
  gdcm::SmartPointer<gdcm::File> file = new gdcm::File; // empty file
  gdcm::FileDerivation fd;
  const char ReferencedSOPClassUID[] = "1.2.840.10008.5.1.4.1.1.7"; // Secondary Capture
  // create a new frameOfRefenceUID
  gdcm::UIDGenerator fuid;
  fuid.SetRoot("1.3.6.1.4.1.45037");
  // do we need a new one here? - only if we don't find one from before
  if (frameOfReferenceUID == "")
    frameOfReferenceUID = fuid.Generate();

  fd.AddReference(ReferencedSOPClassUID, frameOfReferenceUID.c_str());
  fd.SetPurposeOfReferenceCodeSequenceCodeValue(
      121324); // segmentation  (see
               // https://github.com/malaterre/GDCM/blob/master/Source/MediaStorageAndFileFormat/gdcmFileDerivation.cxx)
  // CID 7203 Image Derivation
  // { "DCM",113072,"Multiplanar reformatting" },
  fd.SetDerivationCodeSequenceCodeValue(113076);
  fd.SetFile(*file);
  // If all Code Value are ok the filter will execute properly
  if (!fd.Derive()) {
    std::cerr << "Sorry could not derive using input info" << std::endl;
    return;
  }
  gdcm::DataSet &ds = fd.GetFile().GetDataSet();
  gdcm::Anonymizer ano;
  ano.SetFile(fd.GetFile());
  std::string seriesDescription;
  int seriesNumber;
  while (itr != end) {
    itk::MetaDataObjectBase::Pointer entry = itr->second;
    MetaDataStringType::Pointer entryvalue = dynamic_cast<MetaDataStringType *>(entry.GetPointer());
    if (entryvalue) {
      std::string tagkey = itr->first;
      std::string labelId;
      bool found = itk::GDCMImageIO::GetLabelFromTag(tagkey, labelId);
      std::string tagvalue = entryvalue->GetMetaDataObjectValue();
      if (strcmp(tagkey.c_str(), "0008|103e") == 0) {
        seriesDescription = tagvalue;
      }
      if (strcmp(tagkey.c_str(), "0020|0011") == 0) {
        seriesNumber = atoi(tagvalue.c_str());
      }
      //              if (strcmp(tagkey.c_str(), "0020|1041") == 0) {
      //                // don't overwrite the slice position
      //                ++itr;
      //                continue;
      //              }
      // change window level from -400..600 to 150..180 (why don't we use the computed values? or 0 and 255?)
      if (strcmp(tagkey.c_str(), "0028|1050") == 0) {
        tagvalue = std::string("150");
      }
      if (strcmp(tagkey.c_str(), "0028|1051") == 0) {
        tagvalue = std::string("260");
      }

      unsigned int f1;
      unsigned int f2;
      sscanf(tagkey.c_str(), "%x|%x", &f1, &f2);
      ano.Replace(gdcm::Tag(f1, f2), tagvalue.c_str());
    }
    ++itr;
  }
  gdcm::Attribute<0x0008, 0x2111> at1; // Derivative Description
  at1.SetValue("Fused Segmentation");
  ds.Replace(at1.GetAsDataElement());

  gdcm::Attribute<0x0008, 0x0060> at2; // Derivative Description
  at2.SetValue("MR"); // TODO: this should be more general
  ds.Replace(at2.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x000E> at3;
  at3.SetValue(newFusedSeriesInstanceUID);
  ds.Replace(at3.GetAsDataElement());

  gdcm::Attribute<0x0008, 0x103E> at4;
  std::string extension = " (fused segmentation)";
  std::ostringstream value;
  value.str("");
  value << seriesDescription;
  // This is a long string and there is a 64 character limit in the
  // standard
  unsigned lengthDesc = value.str().length();
  std::string seriesDesc(value.str(), 0, lengthDesc + extension.length() > 64 ? 64 - extension.length() : lengthDesc + extension.length());
  // itk::EncapsulateMetaData<std::string>(dictionary, "0008|103e", seriesDesc + extension);
  at4.SetValue(seriesDesc + extension);
  ds.Replace(at4.GetAsDataElement());

  // seriesInstance
  gdcm::Attribute<0x0020, 0x0011> at5;
  at5.SetValue(1000 + seriesNumber + 3);
  ds.Replace(at5.GetAsDataElement());

  // use a unique SOPInstanceUID
  gdcm::Attribute<0x0008, 0x0018> at6;
  at6.SetValue(newFusedSOPInstanceUID);
  ds.Replace(at6.GetAsDataElement());

  gdcm::Attribute<0x0008, 0x0008> at_image_type;
  static const gdcm::CSComp values[] = {"DERIVED","SECONDARY"};
  at_image_type.SetValues( values, 2, true ); // true => copy data !
  if ( ds.FindDataElement( at_image_type.GetTag() ) ) {
    const gdcm::DataElement &de = ds.GetDataElement( at_image_type.GetTag() );
    //at_image_type.SetFromDataElement( de );
    // Make sure that value #1 is at least 'DERIVED', so override in all cases:
    at_image_type.SetValue( 0, values[0] );
    at_image_type.SetValue( 1, values[1] );
  }
  ds.Replace( at_image_type.GetAsDataElement() );

  // image position patient from input
  // These values are actually not getting written to the files (RGB has no origin, values are 0\0\0, but see set origin further down)
  gdcm::Attribute<0x0020, 0x0032> at7;
  at7.SetValue(origin3D[0], 0);
  at7.SetValue(origin3D[1], 1);
  at7.SetValue(origin3D[2], 2);
  ds.Replace(at7.GetAsDataElement());
  std::ostringstream value2;
  value2.str("");
  at7.Print(value2);
  // fprintf(stdout, "origin is now supposed to be: %lf\\%lf\\%lf %s\n", origin3D[0], origin3D[1], origin3D[2], value2.str().c_str());
  // For RGB we can set this to make sure they show up at the right location in Horos/OsiriX
  image.SetOrigin(0, origin3D[0]);
  image.SetOrigin(1, origin3D[1]);
  image.SetOrigin(2, origin3D[2]);

  gdcm::Attribute<0x0018, 0x0050> at8;
  at8.SetValue(sliceThickness);
  ds.Replace(at8.GetAsDataElement());

  /* does not work 
  gdcm::Attribute<0x0020, 0x0037> at9;
  at9.SetValue(imageOrientationField[0], 0);
  at9.SetValue(imageOrientationField[1], 1);
  at9.SetValue(imageOrientationField[2], 2);
  at9.SetValue(imageOrientationField[3], 3);
  at9.SetValue(imageOrientationField[4], 4);
  at9.SetValue(imageOrientationField[5], 5);
  ds.Replace(at9.GetAsDataElement());
  */
  // this seems to work
  image.SetDirectionCosines(imageOrientationField);

  // gdcm::Attribute<0x0020, 0x0013> at10;
  // at10.SetValue(imageInstance);
  // ds.Replace(at10.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x1041> at11;
  at11.SetValue(sliceLocation);
  ds.Replace(at11.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x0012> at12;
  at12.SetValue(1000 + acquisitionNumber + 3);
  ds.Replace(at12.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x0013> at13;
  at13.SetValue(imageInstance); // count starts at 1 and increments for all slices
  ds.Replace(at13.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x0052> at14;
  at14.SetValue(frameOfReferenceUID.c_str());
  ds.Replace(at14.GetAsDataElement());

  gdcm::Attribute<0x0020, 0x000e> at15;
  at15.SetValue(newFusedSeriesInstanceUID);
  ds.Replace(at15.GetAsDataElement());


  std::time_t t = std::time(nullptr);
  char mbstr[100];
  gdcm::Attribute<0x0008, 0x0021> at16;
  if (std::strftime(mbstr, sizeof(mbstr), "%Y%m%d", std::localtime(&t))) {
    // report->SeriesDate = std::string(mbstr);
    at16.SetValue(mbstr);
    ds.Replace(at16.GetAsDataElement());
  }
  gdcm::Attribute<0x0008, 0x0031> at17;
  if (std::strftime(mbstr, sizeof(mbstr), "%H%M%S", std::localtime(&t))) {
    at17.SetValue(mbstr);
    ds.Replace(at17.GetAsDataElement());
  }

  gdcm::ImageWriter writer;
  writer.SetImage(image);
  writer.SetFile(fd.GetFile());
  // std::ostringstream o;
  // o << outputSeries << "/dicom" << i << ".dcm";
  writer.SetFileName(p_out.c_str());
  if (!writer.Write()) {
    return;
  }

  return;
}

// remove all polygons for a series that are old, based on ContributionDateTime
void keepOnlyLast(std::vector<Polygon> *storage) {
  // keep a list of all SeriesInstanceUIDs and their newest ContributionDateTime
  std::map<std::string, std::string> seriesByContributionDateTime;
  for (int i = 0; i < storage->size(); i++) {
    std::string ReferencedSeriesInstanceUID = (*storage)[i].ReferencedSeriesInstanceUID;
    std::string d = (*storage)[i].ContributionDateTime;
    if (auto p = seriesByContributionDateTime.find(ReferencedSeriesInstanceUID); p == seriesByContributionDateTime.end()) {
      seriesByContributionDateTime.insert(std::pair<std::string, std::string>{ReferencedSeriesInstanceUID,d});
    } else {
      // already in there, is our date newer?
      std::string d_in_there = p->second;
      if (d > d_in_there) {
        // we found a newer date (larger string), use that date for this ReferencedSeriesInstanceUID
        seriesByContributionDateTime[p->first] = d;
      }
    }
  }
  // now remove all non-matching storage entries
  std::vector<Polygon>::iterator iter;
  for (iter = storage->begin(); iter != storage->end();) {
    std::string ReferencedSeriesInstanceUID = iter->ReferencedSeriesInstanceUID;
    std::string ContributionDateTime = iter->ContributionDateTime;
    if (auto p = seriesByContributionDateTime.find(ReferencedSeriesInstanceUID); p != seriesByContributionDateTime.end()) {
      std::string d = p->second;
      if (d != ContributionDateTime) {
        // must be an old entry, delete it now
        iter = storage->erase(iter);
        continue;
      }
    }
    ++iter;
  } 
}

bool invalidChar(char c) { return !isprint(static_cast<unsigned char>(c)); }
void stripUnicode(std::string &str) { str.erase(remove_if(str.begin(), str.end(), invalidChar), str.end()); }

bool parseForPolygons(std::string input, std::vector<Polygon> *storage, std::map<std::string, SOPInstanceUIDInformation> *SOPInstanceUID2SeriesInstanceUID, bool verbose) {
  // read from input and create polygon structs in storage
  // a local cache of the Series that might be referenced

  // First collect all information from real images (ignore PR and RTSTRUCT). fill in the information into the SOPInstanceUID2SeriesInstanceUID map.
  for (boost::filesystem::recursive_directory_iterator end, dir(input); dir != end; ++dir) {
    // std::cout << *dir << "\n";  // full path
    // std::cout << dir->path().filename() << "\n"; // just last bit
    std::string filename = dir->path().string();
    // this could be a folder ... don't try to read folders as files
    if (boost::filesystem::is_directory(dir->path())) {
      continue; // ignore
    }

    // filter out some files that we expect but that are not DICOM
    boost::filesystem::path p(filename);
    if (p.extension() == ".json") {
      continue; // ignore this file
    }

    // Instantiate the reader:
    gdcm::Reader reader;
    reader.SetFileName(filename.c_str());
    if (!reader.Read()) {
      if (verbose) {
        std::cerr << "Could not read  \"" << filename << "\" as DICOM, ignore." << std::endl;
      }
      continue;
    }

    // The output of gdcm::Reader is a gdcm::File
    gdcm::File &file = reader.GetFile();

    // the dataset is the the set of element we are interested in:
    gdcm::DataSet &ds = file.GetDataSet();

    std::string SeriesInstanceUID;
    std::string SOPInstanceUID;

    gdcm::Attribute<0x0008, 0x0060> modalityAttr;
    if (ds.FindDataElement( gdcm::Tag(0x0008, 0x0060)))
      modalityAttr.Set(ds);

    if (std::string(modalityAttr.GetValue()) != std::string("PR") && std::string(modalityAttr.GetValue()) != std::string("RTSTRUCT")) { // PR's and RTSTRUCT's might reference these
      // we should create a cache here for the SeriesInstanceUID the ReferencedSOPInstanceUID might point to
      gdcm::Attribute<0x0020, 0x000E> seriesinstanceuidAttr;
      seriesinstanceuidAttr.Set(ds);
      SeriesInstanceUID = seriesinstanceuidAttr.GetValue();
      if (SeriesInstanceUID.length() > 0 && SeriesInstanceUID.back() == '\0')
        SeriesInstanceUID.replace(SeriesInstanceUID.end() - 1, SeriesInstanceUID.end(), "");

      gdcm::Attribute<0x0008, 0x0018> sopInstanceUIDAttr;
      sopInstanceUIDAttr.Set(ds);
      SOPInstanceUID = sopInstanceUIDAttr.GetValue();
      if (SOPInstanceUID.back() == '\0')
        SOPInstanceUID.replace(SOPInstanceUID.end() - 1, SOPInstanceUID.end(), "");

      double origin3D[3] = {0, 0, 0};
      gdcm::Attribute<0x0020, 0x0032> imagePositionPatientAttr;
      if (ds.FindDataElement( gdcm::Tag(0x0020, 0x0032))) { // not all images have this tag, but we need it for the cache
        imagePositionPatientAttr.Set(ds);
        origin3D[0] = imagePositionPatientAttr.GetValue(0);
        origin3D[1] = imagePositionPatientAttr.GetValue(1);
        origin3D[2] = imagePositionPatientAttr.GetValue(2);
      }

      double imageOrientationField[6] = {0, 0, 0, 0, 0, 0};
      gdcm::Attribute<0x0020, 0x0037> imageOrientationPatientAttr;
      if (ds.FindDataElement( gdcm::Tag(0x0020, 0x0037))) { // not all images have this tag, but we need it for the cache
        imageOrientationPatientAttr.Set(ds);
        imageOrientationField[0] = imageOrientationPatientAttr.GetValue(0);
        imageOrientationField[1] = imageOrientationPatientAttr.GetValue(1);
        imageOrientationField[2] = imageOrientationPatientAttr.GetValue(2);
        imageOrientationField[3] = imageOrientationPatientAttr.GetValue(3);
        imageOrientationField[4] = imageOrientationPatientAttr.GetValue(4);
        imageOrientationField[5] = imageOrientationPatientAttr.GetValue(5);
      }
      SOPInstanceUIDInformation info;
      info.SeriesInstanceUID = SeriesInstanceUID;
      // add also the ImagePositionPatient
      info.ImagePositionPatient = std::vector<double>{origin3D[0], origin3D[1], origin3D[2]};
      // add also the ImageOrientationPatient
      info.ImageOrientationPatient = std::vector<double>{imageOrientationField[0], imageOrientationField[1], imageOrientationField[2], imageOrientationField[3], imageOrientationField[4], imageOrientationField[5]};

      // fprintf(stdout, " add to cache %s -> %s\n", SOPInstanceUID.c_str(), SeriesInstanceUID.c_str());
      SOPInstanceUID2SeriesInstanceUID->insert(std::pair<std::string, SOPInstanceUIDInformation>(SOPInstanceUID, info));
      continue;
    }
  }

  // Now parse again to look for PR and RTSTRUCT files only (extract polygons)
  for (boost::filesystem::recursive_directory_iterator end, dir(input); dir != end; ++dir) {
    // std::cout << *dir << "\n";  // full path
    // std::cout << dir->path().filename() << "\n"; // just last bit
    std::string filename = dir->path().string();
    // this could be a folder ... don't try to read folders as files
    if (boost::filesystem::is_directory(dir->path())) {
      continue; // ignore
    }

    // filter out some files that we expect but that are not DICOM
    boost::filesystem::path p(filename);
    if (p.extension() == ".json") {
      continue; // ignore this file
    }

    // Instantiate the reader:
    gdcm::Reader reader;
    reader.SetFileName(filename.c_str());
    if (!reader.Read()) {
      if (verbose) {
        std::cerr << "Could not read  \"" << filename << "\" as DICOM, ignore." << std::endl;
      }
      continue;
    }

    // The output of gdcm::Reader is a gdcm::File
    gdcm::File &file = reader.GetFile();

    // the dataset is the the set of element we are interested in:
    gdcm::DataSet &ds = file.GetDataSet();

    // is this Modality PR?
    std::string SeriesInstanceUID;
    std::string StudyInstanceUID;
    std::string SOPInstanceUID;
    std::string Modality;
    std::string PatientID;
    std::string PatientName;
    std::string ContributionDateTime; 

    const gdcm::Tag graphicType(0x0070, 0x0023);              // GraphicType
    const gdcm::Tag numberOfGraphicPoints(0x0070, 0x0021);    // NumberOfGraphicPoints
    const gdcm::Tag graphicData(0x0070, 0x0022);              // GraphicData - n-tupel of Single
    const gdcm::Tag graphicObjectSequence(0x0070, 0x0009);    // GraphicObjectSequence
    const gdcm::Tag textObjectSequence(0x0070, 0x0008);       // TextObjectSequence
    const gdcm::Tag unformattedTextValue(0x0070, 0x0006);     // unformattedTextValue
    const gdcm::Tag referencedImageSequence(0x0008, 0x1140);  // ReferencedImageSequence its inside 0x0070,0x0001
    const gdcm::Tag referencedSOPInstanceUID(0x0008, 0x1155); // ReferencedSOPInstanceUID
    const gdcm::Tag contributionDateTime(0x0018, 0xA002);     // ContributionDateTime
    const gdcm::Tag contourImageSequence(0x3006, 0x0016);     // ContourImageSequence
    const gdcm::Tag contourGeometricType(0x3006, 0x0042);     // ContourGeometricType
    const gdcm::Tag numberOfContourPoints(0x3006, 0x0046);    // NumberOfContourPoints
    const gdcm::Tag contourData(0x3006, 0x0050);              // ContourData

    gdcm::Attribute<0x0008, 0x0060> modalityAttr;
    if (ds.FindDataElement( gdcm::Tag(0x0008, 0x0060)))
      modalityAttr.Set(ds);

    if (std::string(modalityAttr.GetValue()) != std::string("PR") && std::string(modalityAttr.GetValue()) != std::string("RTSTRUCT")) { // PR's and RTSTRUCT's might reference these
      // we handeled these already in our first loop, we just need to skip them here
      continue;
    }

    // The following code is for "PR" modality, we should support RTSTRUCT as well.
    // get the PatientID and PatientName
    gdcm::Attribute<0x0010, 0x0020> patientIDAttr;
    patientIDAttr.Set(ds);
    PatientID = patientIDAttr.GetValue();

    gdcm::Attribute<0x0010, 0x0010> patientNameAttr;
    patientNameAttr.Set(ds);
    PatientName = patientNameAttr.GetValue();

    // get the StudyInstanceUID
    gdcm::Attribute<0x0020, 0x000D> studyinstanceuidAttr;
    studyinstanceuidAttr.Set(ds);
    StudyInstanceUID = studyinstanceuidAttr.GetValue();
    // fprintf(stdout, " found StudyInstanceUID: %s\n", StudyInstanceUID.c_str());

    // get the StudyInstanceUID
    gdcm::Attribute<0x0020, 0x000E> seriesinstanceuidAttr;
    seriesinstanceuidAttr.Set(ds);
    SeriesInstanceUID = seriesinstanceuidAttr.GetValue();
    if (verbose) {
      fprintf(stdout, " \033[0;32mfound\033[0m SeriesInstanceUID [%s]: \033[0;33m%s\033[0m\n", modalityAttr.GetValue().c_str(), SeriesInstanceUID.c_str());
    }

    // The following code is specific for PR
    if (std::string(modalityAttr.GetValue()) == std::string("PR")) {


      // get the ContributionDateTime for Sectra from sequence 0018,a001 item 0040,a170
      // (0018,a001) SQ (Sequence with explicit length #=1)      # 148, 1 Unknown Tag & Data
      //  (fffe,e000) na (Item with explicit length #=5)          # 140, 1 Item
      //    (0008,0070) LO [SECTRA]                                 #   6, 1 Unknown Tag & Data
      //    (0008,0080) LO [-]                                      #   2, 1 Unknown Tag & Data
      //    (0008,1010) SH [DICOM_QR_SCP]                           #  12, 1 Unknown Tag & Data
      //    (0018,a002) DT [20240314170104]                         #  14, 1 Unknown Tag & Data
      //    (0040,a170) SQ (Sequence with explicit length #=1)      #  62, 1 Unknown Tag & Data
      //      (fffe,e000) na (Item with explicit length #=3)          #  54, 1 Item
      //        (0008,0100) SH [109103]                                 #   6, 1 Unknown Tag & Data
      //        (0008,0102) SH [DCM]                                    #   4, 1 Unknown Tag & Data
      //        (0008,0104) LO [Modifying Equipment]                    #  20, 1 Unknown Tag & Data
      //      (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      //    (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
      //  (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      //(fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
      const gdcm::DataElement &de_sectra = ds.GetDataElement(gdcm::Tag(0x0018, 0xA001));
      // SequenceOfItems * sqi = (SequenceOfItems*)de.GetSequenceOfItems();
      gdcm::SmartPointer<gdcm::SequenceOfItems> sqi2 = de_sectra.GetValueAsSQ();
      if (sqi2) {
        gdcm::SequenceOfItems::SizeType nitems = sqi2->GetNumberOfItems();
        // fprintf(stdout, "found %lu items\n", nitems);
        for (int itemNr = 1; itemNr <= nitems; itemNr++) { // we should create our polys at this level....
          gdcm::Item &item = sqi2->GetItem(itemNr);
          gdcm::DataSet &subds = item.GetNestedDataSet();

          gdcm::Attribute<0x0018, 0xA002> contributionDateTimeAttr;
          contributionDateTimeAttr.Set(subds);
          ContributionDateTime = contributionDateTimeAttr.GetValue();
        }
      }

      const gdcm::DataElement &de = ds.GetDataElement(gdcm::Tag(0x0070, 0x0001));
      // SequenceOfItems * sqi = (SequenceOfItems*)de.GetSequenceOfItems();
      gdcm::SmartPointer<gdcm::SequenceOfItems> sqi = de.GetValueAsSQ();
      if (sqi) {

        /* (0070,0009) SQ (Sequence with explicit length #=1)      # 180, 1 GraphicObjectSequence
              (fffe,e000) na (Item with explicit length #=6)          # 172, 1 Item
                (0070,0005) CS [PIXEL]                                  #   6, 1 GraphicAnnotationUnits
                (0070,0020) US 2                                        #   2, 1 GraphicDimensions
                (0070,0021) US 13                                       #   2, 1 NumberOfGraphicPoints
                (0070,0022) FL 92\113\99\129\110\142\132\146\153\135\164\118\172\98\162\75\132\67... # 104,26 GraphicData
                (0070,0023) CS [POLYLINE]                               #   8, 1 GraphicType
                (0070,0024) CS [N]                                      #   2, 1 GraphicFilled
              (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
            (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
            */

        gdcm::SequenceOfItems::SizeType nitems = sqi->GetNumberOfItems();
        // fprintf(stdout, "found %lu items\n", nitems);
        for (int itemNr = 1; itemNr <= nitems; itemNr++) { // we should create our polys at this level....

          Polygon poly;
          poly.StudyInstanceUID = boost::algorithm::trim_copy(StudyInstanceUID);
          poly.ContributionDateTime = boost::algorithm::trim_copy(ContributionDateTime);
          // the string above might contain a utf-8 version of a null character
          if (poly.StudyInstanceUID.back() == '\0')
            poly.StudyInstanceUID.replace(poly.StudyInstanceUID.end() - 1, poly.StudyInstanceUID.end(), "");
          poly.SeriesInstanceUID = boost::algorithm::trim_copy(SeriesInstanceUID);
          // the string above might contain a utf-8 version of a null character
          if (poly.SeriesInstanceUID.back() == '\0')
            poly.SeriesInstanceUID.replace(poly.SeriesInstanceUID.end() - 1, poly.SeriesInstanceUID.end(), "");
          poly.Filename = filename;
          poly.PatientID = PatientID;
          if (poly.StudyInstanceUID.back() == '\0')
            poly.PatientID.replace(poly.PatientID.end() - 1, poly.PatientID.end(), "");
          poly.PatientName = PatientName;
          if (poly.PatientName.back() == '\0')
            poly.PatientName.replace(poly.PatientName.end() - 1, poly.PatientName.end(), "");

          gdcm::Item &item = sqi->GetItem(itemNr);
          gdcm::DataSet &subds = item.GetNestedDataSet();

          // lookup the ReferencedImageSequence
          /*    (0008,1140) SQ (Sequence with explicit length #=1)      # 114, 1 ReferencedImageSequence
                  (fffe,e000) na (Item with explicit length #=2)          # 106, 1 Item
                    (0008,1150) UI =MRImageStorage                          #  26, 1 ReferencedSOPClassUID
                    (0008,1155) UI [1.3.6.1.4.1.45037.091a6b29babb817c5ffcc7199d0c0de4cf9d52c155360] #  64, 1 ReferencedSOPInstanceUID
                  (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
                (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
          */
          if (!subds.FindDataElement(referencedImageSequence)) {
            if (verbose)
              fprintf(stdout, " %d does not have a referenced image sequence\n", itemNr);
            continue;
          } else {
            if (verbose)
              fprintf(stdout, " [item %d] \033[0;32mfound\033[0m a ReferencedImageSequence\n", itemNr);
          }
          const gdcm::DataElement &de3 = subds.GetDataElement(referencedImageSequence);
          gdcm::SmartPointer<gdcm::SequenceOfItems> sqiReferencedImageSequence = de3.GetValueAsSQ();
          gdcm::SequenceOfItems::SizeType nitems3 = sqiReferencedImageSequence->GetNumberOfItems();
          // fprintf(stdout, " referenced image sequence with %lu item(-s)\n", nitems3);
          for (int itemNr2 = 1; itemNr2 <= nitems3; itemNr2++) {
            gdcm::Item &item3 = sqiReferencedImageSequence->GetItem(itemNr2);
            gdcm::DataSet &subds3 = item3.GetNestedDataSet();
            if (!subds3.FindDataElement(referencedSOPInstanceUID)) {
              if (verbose)
                fprintf(stdout, " %d no referencedSOPInstanceUID\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deReferencedSOPInstanceUID = subds3.GetDataElement(referencedSOPInstanceUID);
            const gdcm::ByteValue *bv = deReferencedSOPInstanceUID.GetByteValue();
            std::string refUID(bv->GetPointer(), bv->GetLength());
            if (verbose)
              fprintf(stdout, " \033[0;32mfound\033[0m: %s as ReferencedSOPInstanceUID\n", refUID.c_str());
            poly.ReferencedSOPInstanceUID = boost::algorithm::trim_copy(refUID);
            // the string above might contain a utf-8 version of a null character
            if (poly.ReferencedSOPInstanceUID.back() == '\0')
              poly.ReferencedSOPInstanceUID.replace(poly.ReferencedSOPInstanceUID.end() - 1, poly.ReferencedSOPInstanceUID.end(), "");
          }

          //
          // this is for items in 0070,0008 textObjectSequence
          //
          if (subds.FindDataElement(textObjectSequence)) { // optional
            /*
                (0070,0008) SQ (Sequence with explicit length #=1)      # 150, 1 TextObjectSequence
                  (fffe,e000) na (Item with explicit length #=4)          # 142, 1 Item
                    (0070,0004) CS [PIXEL]                                  #   6, 1 AnchorPointAnnotationUnits
                    (0070,0006) ST [Min/Max: 7 / 349
            Mean: 132, Deviation: 103
            Total: 657?860
            Pixel... #  94, 1 UnformattedTextValue
                    (0070,0014) FL 190.5\108.5                              #   8, 2 AnchorPoint
                    (0070,0015) CS [Y]                                      #   2, 1 AnchorPointVisibility
                  (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
                (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
            */
            const gdcm::DataElement &de2 = subds.GetDataElement(textObjectSequence);
            gdcm::SmartPointer<gdcm::SequenceOfItems> sqiTextObjectSequence = de2.GetValueAsSQ();
            gdcm::SequenceOfItems::SizeType nitems2 = sqiTextObjectSequence->GetNumberOfItems();
            if (verbose)
              fprintf(stdout, " unformatted text object sequence with %lu item%s\n", nitems2, nitems2!=1?"s":"");
            for (int itemNr2 = 1; itemNr2 <= nitems2; itemNr2++) {
              gdcm::Item &item2 = sqiTextObjectSequence->GetItem(itemNr2);
              gdcm::DataSet &subds2 = item2.GetNestedDataSet();
              if (!subds2.FindDataElement(unformattedTextValue)) {
                if (verbose)
                  fprintf(stdout, " %d no unformatted text value\n", itemNr2);
                continue;
              }
              const gdcm::DataElement &deUnformattedTextValue = subds2.GetDataElement(unformattedTextValue);
              const gdcm::ByteValue *bv = deUnformattedTextValue.GetByteValue();
              std::string uTV(bv->GetPointer(), bv->GetLength());
              poly.UnformattedTextValue = boost::algorithm::trim_copy(uTV);
            }
          }

          //
          // this is for items in 0070,0001, now we need to look for 0070,0009
          //
          if (!subds.FindDataElement(graphicObjectSequence)) {
            // fprintf(stdout, " %d does not have GraphicObjectSequence\n", itemNr);
            continue;
          } else {
            // fprintf(stdout, " %d \033[0;32mfound\033[0m a GraphicObjectSequence\n", itemNr);
          }
          const gdcm::DataElement &de2 = subds.GetDataElement(graphicObjectSequence);
          gdcm::SmartPointer<gdcm::SequenceOfItems> sqiGraphicObjectSequence = de2.GetValueAsSQ();
          gdcm::SequenceOfItems::SizeType nitems2 = sqiGraphicObjectSequence->GetNumberOfItems();
          if (verbose)
            fprintf(stdout, " graphic object sequence with %lu item%s\n", nitems2, nitems2!=1?"s":"");
          for (int itemNr2 = 1; itemNr2 <= nitems2; itemNr2++) {
            gdcm::Item &item2 = sqiGraphicObjectSequence->GetItem(itemNr2);
            gdcm::DataSet &subds2 = item2.GetNestedDataSet();
            if (!subds2.FindDataElement(graphicType)) {
              if (verbose)
                fprintf(stdout, " %d no graphic type\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deGraphicType = subds2.GetDataElement(graphicType);
            const gdcm::ByteValue *bv = deGraphicType.GetByteValue();
            std::string gT(bv->GetPointer(), bv->GetLength());

            if (!subds2.FindDataElement(numberOfGraphicPoints)) {
              if (verbose)
                fprintf(stdout, " %d no number of graphic points\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deNumberOfGraphicPoints = subds2.GetDataElement(numberOfGraphicPoints);
            // std::string nGP = gdcm::DirectoryHelper::GetStringValueFromTag(numberOfGraphicPoints, subds2);
            const gdcm::ByteValue *bv2 = deNumberOfGraphicPoints.GetByteValue();
            std::string nGP(bv2->GetPointer(), bv2->GetLength());
            int numberOfPoints = 0;
            if (nGP.length() > 0) {
              try {
                numberOfPoints = std::stoi(nGP);
              } catch (const std::exception& e) {
                numberOfPoints = static_cast<int>(nGP[0]);
                //std::cerr << "Invalid NumberOfContourPoints: " << nGP << std::endl;
                //continue;
              }
            }

            if (!subds2.FindDataElement(graphicData)) {
              if (verbose)
                fprintf(stdout, " %d no graphic data\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deGraphicData = subds2.GetDataElement(graphicData);
            const gdcm::ByteValue *bv3 = deGraphicData.GetByteValue();
            std::string gD(bv3->GetPointer(), bv3->GetLength());

            // we can read the values now based on the value representation (VR::FL is single float)
            gdcm::Element<gdcm::VR::FL, gdcm::VM::VM1_n> elwc;
            gdcm::VR vr = gdcm::VR::FL;
            unsigned int vrsize = vr.GetSizeof();
            unsigned int count = gD.size() / vrsize;
            elwc.SetLength(count * vrsize);
            std::stringstream ss1;
            ss1.str(gD);
            elwc.Read(ss1);
            poly.coords.resize(elwc.GetLength());
            for (unsigned int i = 0; i < elwc.GetLength(); ++i) {
              poly.coords[i] = elwc.GetValue(i);
            }
            poly.extractedFrom = "PR";
            // now store the poly
            storage->push_back(poly);
            if (verbose) {
              std::string utv = poly.UnformattedTextValue;
              stripUnicode(utv);
              fprintf(stdout, " added poly with %lu points (\"%s\")\n", poly.coords.size(), utv.c_str());
            }
          }
        }
      } else {
        if (verbose)
          fprintf(stdout, "\033[0;31mWarning\033[0m: no GraphicAnnotationSequence (0070,0001) in %s\n", filename.c_str());
      }
    } else if (std::string(modalityAttr.GetValue()) == std::string("RTSTRUCT")) {
      // This is from a GammaPlan structured report. Other RTSTRUCTS might be different.
      //(3006,0039) SQ (Sequence with explicit length #=1)      # 27266, 1 ROIContourSequence
      //  (fffe,e000) na (Item with explicit length #=3)          # 27258, 1 Item
      //    (3006,002a) IS [255\0\255]                              #  10, 3 ROIDisplayColor
      //    (3006,0040) SQ (Sequence with explicit length #=11)     # 27222, 1 ContourSequence
      //      (fffe,e000) na (Item with explicit length #=4)          # 742, 1 Item
      //        (3006,0016) SQ (Sequence with explicit length #=1)      # 110, 1 ContourImageSequence
      //          (fffe,e000) na (Item with explicit length #=2)          # 102, 1 Item
      //            (0008,1150) UI =MRImageStorage                          #  26, 1 ReferencedSOPClassUID
      //            (0008,1155) UI [1.2.840.113619.2.311.291297276552840453996556143898432101230] #  60, 1 ReferencedSOPInstanceUID
      //          (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      //        (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
      //        (3006,0042) CS [CLOSED_PLANAR]                          #  14, 1 ContourGeometricType
      //        (3006,0046) IS [16]                                     #   2, 1 NumberOfContourPoints
      //        (3006,0050) DS [-14.9715973\-0.611151123\-23.7536011\-14.7715973\-0.911151123\-23.... # 584,48 ContourData
      //      (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      //      (fffe,e000) na (Item with explicit length #=4)          # 1090, 1 Item
      //        (3006,0016) SQ (Sequence with explicit length #=1)      # 110, 1 ContourImageSequence
      //          (fffe,e000) na (Item with explicit length #=2)          # 102, 1 Item
      //            (0008,1150) UI =MRImageStorage                          #  26, 1 ReferencedSOPClassUID
      //            (0008,1155) UI [1.2.840.113619.2.311.195967307113154346520197723647235647212] #  60, 1 ReferencedSOPInstanceUID
      //          (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      //        (fffe,e0dd) na (SequenceDelimitationItem for re-encod.) #   0, 0 SequenceDelimitationItem
      //        (3006,0042) CS [CLOSED_PLANAR]                          #  14, 1 ContourGeometricType
      //        (3006,0046) IS [26]                                     #   2, 1 NumberOfContourPoints
      //        (3006,0050) DS [-15.5715973\-0.511151123\-24.7536011\-15.3715973\-1.11115112\-24.7... # 932,78 ContourData
      //      (fffe,e00d) na (ItemDelimitationItem for re-encoding)   #   0, 0 ItemDelimitationItem
      // ...

      const gdcm::DataElement &de = ds.GetDataElement(gdcm::Tag(0x3006, 0x0039));
      // SequenceOfItems * sqi = (SequenceOfItems*)de.GetSequenceOfItems();
      gdcm::SmartPointer<gdcm::SequenceOfItems> sqi = de.GetValueAsSQ();
      if (sqi) {
        gdcm::SequenceOfItems::SizeType nitems = sqi->GetNumberOfItems();
        // number of ROIContourSequence items (masks) in this RTSTRUCT
        // What do we do if we find more than one? We just use the first one, but we should warn about this.
        if (nitems > 1) {
          if (verbose) {
            fprintf(stdout, " \033[0;31mWarning\033[0m: found more than one ROIContourSequence in \"%s\", only the first one will be used\n", filename.c_str());
          }
        }
        int usedROIContourSequenceItem = 1;

        gdcm::Item &roiContourSequenceItem = sqi->GetItem(usedROIContourSequenceItem);
        gdcm::DataSet &subds = roiContourSequenceItem.GetNestedDataSet();
       
        // we want to look into the ContourSequence (3006,0040) to find the contour data
        const gdcm::DataElement &de2 = subds.GetDataElement(gdcm::Tag(0x3006, 0x0040)); // a CountourSequence
        gdcm::SmartPointer<gdcm::SequenceOfItems> sqi2 = de2.GetValueAsSQ();
        if (sqi2) {
          gdcm::SequenceOfItems::SizeType nitems2 = sqi2->GetNumberOfItems();

          for (int itemNr = 1; itemNr <= nitems2; itemNr++) { // each item is a ContourImageSequence

            Polygon poly;
            poly.StudyInstanceUID = boost::algorithm::trim_copy(StudyInstanceUID);
            poly.ContributionDateTime = boost::algorithm::trim_copy(ContributionDateTime);
            // the string above might contain a utf-8 version of a null character
            if (poly.StudyInstanceUID.back() == '\0')
              poly.StudyInstanceUID.replace(poly.StudyInstanceUID.end() - 1, poly.StudyInstanceUID.end(), "");
            poly.SeriesInstanceUID = boost::algorithm::trim_copy(SeriesInstanceUID);
            // the string above might contain a utf-8 version of a null character
            if (poly.SeriesInstanceUID.back() == '\0')
              poly.SeriesInstanceUID.replace(poly.SeriesInstanceUID.end() - 1, poly.SeriesInstanceUID.end(), "");
            poly.Filename = filename;
            poly.PatientID = PatientID;
            if (poly.StudyInstanceUID.back() == '\0')
              poly.PatientID.replace(poly.PatientID.end() - 1, poly.PatientID.end(), "");
            poly.PatientName = PatientName;
            if (poly.PatientName.back() == '\0')
              poly.PatientName.replace(poly.PatientName.end() - 1, poly.PatientName.end(), "");

            gdcm::Item &item = sqi2->GetItem(itemNr);
            gdcm::DataSet &subds2 = item.GetNestedDataSet();

            // (3006,0016) SQ (Sequence with explicit length #=1)      # 110, 1 ContourImageSequence
            if (!subds2.FindDataElement(contourImageSequence)) {
              if (verbose)
                fprintf(stdout, " %d does not have a contour image sequence\n", itemNr);
              continue;
            } //else {
            //  if (verbose)
            //    fprintf(stdout, " [item %d] \033[0;32mfound\033[0m a ContourImageSequence\n", itemNr);
            //}

            const gdcm::DataElement &de3 = subds2.GetDataElement(contourImageSequence);
            gdcm::SmartPointer<gdcm::SequenceOfItems> sqiReferencedImageSequence = de3.GetValueAsSQ();
            gdcm::SequenceOfItems::SizeType nitems3 = sqiReferencedImageSequence->GetNumberOfItems();
            // fprintf(stdout, " referenced image sequence with %lu item(-s)\n", nitems3);
            // there should be a single item here
            for (int itemNr2 = 1; itemNr2 <= nitems3; itemNr2++) {
              gdcm::Item &item3 = sqiReferencedImageSequence->GetItem(itemNr2);
              gdcm::DataSet &subds3 = item3.GetNestedDataSet();
              if (!subds3.FindDataElement(referencedSOPInstanceUID)) {
                if (verbose)
                  fprintf(stdout, "\033[0;31mWarning\033[0m: %d no referencedSOPInstanceUID\n", itemNr2);
                continue;
              }
              const gdcm::DataElement &deReferencedSOPInstanceUID = subds3.GetDataElement(referencedSOPInstanceUID);
              const gdcm::ByteValue *bv = deReferencedSOPInstanceUID.GetByteValue();
              std::string refUID(bv->GetPointer(), bv->GetLength());
              //if (verbose)
              //  fprintf(stdout, " \033[0;32mfound\033[0m: %s as ReferencedSOPInstanceUID\n", refUID.c_str());
              poly.ReferencedSOPInstanceUID = boost::algorithm::trim_copy(refUID);
              // the string above might contain a utf-8 version of a null character
              if (poly.ReferencedSOPInstanceUID.back() == '\0')
                poly.ReferencedSOPInstanceUID.replace(poly.ReferencedSOPInstanceUID.end() - 1, poly.ReferencedSOPInstanceUID.end(), "");
            }
            // ContourGeometricType (3006,0042) CS [CLOSED_PLANAR]                          #  14, 1 ContourGeometricType
            if (!subds2.FindDataElement(contourGeometricType)) {
              if (verbose)                
                fprintf(stdout, "\033[0;31mWarning\033[0m: %d no contour geometric type\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deContourGeometricType = subds2.GetDataElement(contourGeometricType);
            const gdcm::ByteValue *bv = deContourGeometricType.GetByteValue();
            std::string cGT(bv->GetPointer(), bv->GetLength());
            //if (verbose)              
            //  fprintf(stdout, " \033[0;32mfound\033[0m: %s as ContourGeometricType\n", cGT.c_str());

            cGT = boost::algorithm::trim_copy(cGT);

            // here we could have OPEN_PLANAR (does not make much sense) or CLOSED_XOR 
            if (cGT != "CLOSED_PLANAR") {
              if (verbose)
                fprintf(stdout, "\033[0;31mWarning\033[0m: %d contour geometric type is not CLOSED_PLANAR, skipping\n", itemNr);
              continue;
            }

            // NumberOfContourPoints (3006,0046) IS [16]                                     #   2, 1 NumberOfContourPoints
            if (!subds2.FindDataElement(numberOfContourPoints)) {
              if (verbose)
                fprintf(stdout, "\033[0;31mWarning\033[0m: [item %d] no number of contour points\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deNumberOfContourPoints = subds2.GetDataElement(numberOfContourPoints);
            const gdcm::ByteValue *bv2 = deNumberOfContourPoints.GetByteValue();
            std::string nCP(bv2->GetPointer(), bv2->GetLength());
            int numberOfPoints = 0;
            try { 
              numberOfPoints = std::stoi(nCP);
            } catch (const std::exception& e) {
              std::cerr << "Invalid NumberOfContourPoints: " << nCP << std::endl;
              continue;
            } 
            //if (verbose)              
            //  fprintf(stdout, " \033[0;32mfound\033[0m: %d as NumberOfContourPoints\n", numberOfPoints);

            // ContourData (3006,0050) DS [-14.9715973\-0.611151123\-23.7536011\-14.7715973\-0.911151123\-23.... # 584,48 ContourData
            
            // TODO: The points in ContourData are in 3D, we need to project them onto the plane defined by the image orientation and image position.
            // (Even if the points are in physical coordinates we don't want to convert them to pixel coordinates as this would loose precision.)
            // Information on the orientation and position of the current image are in SOPInstanceUID2SeriesInstanceUID. We can use the 
            // ReferencedSOPInstanceUID to find the corresponding image and then get the orientation and position from there.
            std::vector<double> imageOrigin(3, 0.0);
            std::vector<double> orientation(6, 0.0);
            bool found = false;
            for (auto p = SOPInstanceUID2SeriesInstanceUID->begin(); p != SOPInstanceUID2SeriesInstanceUID->end(); ++p) {
              if (p->first == poly.ReferencedSOPInstanceUID) {
                SOPInstanceUIDInformation info = p->second;
                std::string seriesInstanceUID = info.SeriesInstanceUID;
                imageOrigin = info.ImagePositionPatient;
                orientation = info.ImageOrientationPatient;
                found = true;
                break;
              }
            }
            if (!found) {
              if (verbose)
                fprintf(stdout, "\033[0;31mWarning\033[0m: [item %d] could not find image information for ReferencedSOPInstanceUID %s\n", itemNr, poly.ReferencedSOPInstanceUID.c_str());
              continue;
            }

            if (!subds2.FindDataElement(contourData)) {
              if (verbose)
                fprintf(stdout, "\033[0;31mWarning\033[0m: [item %d] no contour data\n", itemNr);
              continue;
            }
            const gdcm::DataElement &deContourData = subds2.GetDataElement(contourData);
            const gdcm::ByteValue *bv3 = deContourData.GetByteValue();
            std::string cD(bv3->GetPointer(), bv3->GetLength());

            gdcm::Element<gdcm::VR::DS, gdcm::VM::VM1_n> elwc;
            gdcm::VR vr = gdcm::VR::DS;
            unsigned int vrsize = vr.GetSizeof();
            unsigned int count = cD.size() / vrsize;
            elwc.SetLength(count * vrsize);
            std::stringstream ss1;
            ss1.str(cD);
            elwc.Read(ss1);
            // the coordinates are in 3D now, we only want the coordinates in the plane of the image, is it sufficient to just take the first two coordinates?
            // also the coordinates are floating point so not in pixel, should we convert them to pixel coordinates (as float) based on the image origin and spacing?
            poly.coords.resize(numberOfPoints*2); // we only take the first two coordinates of each point
            double minsz, maxsz;
            for (unsigned int i = 0; i < numberOfPoints*3; i+=3) {
              poly.coords[i/3*2] = elwc.GetValue(i);
              poly.coords[i/3*2+1] = elwc.GetValue(i+1);
              if (i == 0) {
                minsz = elwc.GetValue(i+2);
                maxsz = elwc.GetValue(i+2);
              } else {
                if (elwc.GetValue(i+2) < minsz)
                  minsz = elwc.GetValue(i+2);
                if (elwc.GetValue(i+2) > maxsz)
                  maxsz = elwc.GetValue(i+2);
              }
            }
            poly.extractedFrom = "RTSTRUCT";

            if ((maxsz - minsz) > 1e-4) {
              if (verbose)
                fprintf(stdout, "\033[0;31mWarning\033[0m: [item %d] contour points are not in the same plane (x/y with constant z), this is not supported\n", itemNr);
              continue;
            }

            poly.UnformattedTextValue = std::string("ContourGeometricType: " + cGT + ", NumberOfContourPoints: " + nCP + ", ReferencedSOPInstanceUID: " + poly.ReferencedSOPInstanceUID);
            // now store the poly
            storage->push_back(poly);
            if (verbose) {
              std::string utv = poly.UnformattedTextValue;
              stripUnicode(utv);
              fprintf(stdout, " [item %d] \033[0;32mfound\033[0m a poly with %lu points (\"%s\")\n", itemNr, poly.coords.size(), utv.c_str());
            }
          }
        } else {
          if (verbose)
            fprintf(stdout, "\033[0;31mWarning\033[0m: no ContourSequence (3006,0040) in %s\n", filename.c_str());
        }
      }

    }
  }

  return true;
}

ImageType2D::Pointer createMaskFromStorage(ImageType2D::Pointer im2change, std::vector<int> polyIds, std::vector<Polygon> storage) {
  // Use a copy of im2change and return the image of all the masks applied to that slice.
  ImageType2D::Pointer mask = ImageType2D::New();
  ImageType2D::RegionType maskRegionInput = im2change->GetLargestPossibleRegion();
  mask->SetRegions(maskRegionInput);
  mask->Allocate();
  mask->FillBuffer(itk::NumericTraits<PixelType>::Zero);
  mask->SetOrigin(im2change->GetOrigin());
  mask->SetSpacing(im2change->GetSpacing());
  mask->SetDirection(im2change->GetDirection());

  ImageType2D::Pointer lmask = ImageType2D::New();
  lmask->SetRegions(maskRegionInput);
  lmask->Allocate();
  lmask->SetOrigin(im2change->GetOrigin());
  lmask->SetSpacing(im2change->GetSpacing());
  lmask->SetDirection(im2change->GetDirection());

  for (int p = 0; p < polyIds.size(); p++) {
    lmask->FillBuffer(itk::NumericTraits<PixelType>::One);

    using PolygonType = itk::PolygonSpatialObject<2>;
    using PointType = PolygonType::SpatialObjectPointType;
    using PT = typename ImageType2D::PointType;

    auto polygon = PolygonType::New();
    std::vector<PointType> points;
    int storageIdx = polyIds[p]; // we just use the first one
    for (int j = 0; j < storage[storageIdx].coords.size(); j += 2) {
      float v0[2];
      // coordinates are in pixel, we need coordinates based on the bounding box
      int x = storage[storageIdx].coords[j];
      int y = storage[storageIdx].coords[j + 1];

      // the masks in the slice direction appear to be shifted by a voxel, correct this here
      // This seems to be fixed now in Sectra. Reverse this fix for now.
      // New update, shift is required again, make this an option to pr2mask "--ShiftInPlane11".
      if (shiftinplane11) {
        x -= 1;
        y -= 1;
      }

      // limit the coordinates in pixel to the bounding box
      if (x < 0)
        x = 0;
      if (y < 0)
        y = 0;
      if (x > mask->GetLargestPossibleRegion().GetSize()[0] - 1)
        x = mask->GetLargestPossibleRegion().GetSize()[0] - 1;
      if (y > mask->GetLargestPossibleRegion().GetSize()[1] - 1)
        y = mask->GetLargestPossibleRegion().GetSize()[1] - 1;

      // center of the first pixel is at originx and originy
      if (storage[storageIdx].extractedFrom == "PR") {
        PT floatIndex;
        ImageType2D::IndexType index = {x, y};
        lmask->TransformIndexToPhysicalPoint(index, floatIndex);
        v0[0] = floatIndex[0];
        v0[1] = floatIndex[1];
      } else {
        // for RTSTRUCT the coordinates are in physical space, no conversion is needed
        v0[0] = storage[storageIdx].coords[j];
        v0[1] = storage[storageIdx].coords[j+1];
      }
      PointType p1;
      p1.SetPositionInObjectSpace(v0[0], v0[1]);
      points.push_back(p1);
    }
    polygon->SetPoints(points);
    polygon->SetIsClosed(true);
    polygon->Update();

    using FilterType = itk::SpatialObjectToImageFilter<PolygonType, ImageType2D>;
    auto filterSpatialObjectToImage = FilterType::New();
    
    filterSpatialObjectToImage->SetInput(polygon);

    // Define output image grid configuration
    ImageType2D::SizeType size;
    size[0] = mask->GetLargestPossibleRegion().GetSize()[0]; // width in pixels
    size[1] = mask->GetLargestPossibleRegion().GetSize()[1]; // height in pixels
    filterSpatialObjectToImage->SetSize(size);
    
    ImageType2D::SpacingType spacing;
    spacing[0] = mask->GetSpacing()[0]; // 1 pixel = 1.0 mm
    spacing[1] = mask->GetSpacing()[1];
    filterSpatialObjectToImage->SetSpacing(spacing);
    
    ImageType2D::PointType origin;
    origin.Fill(0.0); // Origin at (0,0) mm
    origin = mask->GetOrigin();
    filterSpatialObjectToImage->SetOrigin(origin);

    filterSpatialObjectToImage->SetDirection(mask->GetDirection());

    // Set pixel burn-in values
    filterSpatialObjectToImage->SetInsideValue(1);  // Pixels inside
    filterSpatialObjectToImage->SetOutsideValue(0);   // Pixels outside

    try {
      filterSpatialObjectToImage->Update(); // Triggers the rasterization
    } catch (const itk::ExceptionObject & err) {
      std::cerr << "ExceptionObject caught !" << std::endl;
      std::cerr << err << std::endl;
    }
    // we have a mask now in the filter output
    ImageType2D::Pointer lres = filterSpatialObjectToImage->GetOutput();

    if (0) {
      using InputPolylineType = itk::PolyLineParametricPath<2>;
      InputPolylineType::Pointer inputPolyline = InputPolylineType::New();
      using InputFilterType = itk::PolylineMask2DScanlineImageFilter<ImageType2D, InputPolylineType, ImageType2D>;
      InputFilterType::Pointer filter = InputFilterType::New();
      // tolerance as 1/10 of a voxel, does this do something?
      // double tol = std::min(im2change->GetSpacing()[2], std::min(im2change->GetSpacing()[0], im2change->GetSpacing()[1])) / 10.0;
      double tol = std::min(im2change->GetSpacing()[0], im2change->GetSpacing()[1]) / 10.0;
      filter->SetCoordinateTolerance(tol);
      //int storageIdx = polyIds[p]; // we just use the first one

      using VertexType = InputPolylineType::VertexType;

      // Add vertices to the polyline
      double spacingx = lmask->GetSpacing()[0];
      double spacingy = lmask->GetSpacing()[1];
      double originx = lmask->GetOrigin()[0];
      double originy = lmask->GetOrigin()[1];
      using PT = typename ImageType2D::PointType;

      // With the current algorithm we get a mask that starts after the first index but ends at the last (asymmetric).
      for (int j = 0; j < storage[storageIdx].coords.size(); j += 2) {
        VertexType v0;
        // coordinates are in pixel, we need coordinates based on the bounding box
        int x = storage[storageIdx].coords[j];
        int y = storage[storageIdx].coords[j + 1];

        // the masks in the slice direction appear to be shifted by a voxel, correct this here
        x -= 1;
        y -= 1;

        // limit the coordinates in pixel to the bounding box
        if (x < 0)
          x = 0;
        if (y < 0)
          y = 0;
        if (x > mask->GetLargestPossibleRegion().GetSize()[0] - 1)
          x = mask->GetLargestPossibleRegion().GetSize()[0] - 1;
        if (y > mask->GetLargestPossibleRegion().GetSize()[1] - 1)
          y = mask->GetLargestPossibleRegion().GetSize()[1] - 1;

        // center of the first pixel is at originx and originy
        if (storage[storageIdx].extractedFrom == "PR") {
          PT floatIndex;
          ImageType2D::IndexType index = {x, y};
          lmask->TransformIndexToPhysicalPoint(index, floatIndex);
          v0[0] = floatIndex[0];
          v0[1] = floatIndex[1];
        } else {
          // for RTSTRUCT the coordinates are in physical space, no conversion is needed
          v0[0] = storage[storageIdx].coords[j];
          v0[1] = storage[storageIdx].coords[j+1];
        }
        //v0[0] = (originx) + spacingx * (x);
        //v0[1] = (originy) + spacingy * (y);
        inputPolyline->AddVertex(v0);
      }

      // Connect the input image
      filter->SetInput1(lmask);

      // Connect the Polyline
      filter->SetInput2(inputPolyline);
      try {
        filter->Update();
      } catch (itk::ExceptionObject &err) {
        std::cerr << "ExceptionObject caught !" << std::endl;
        std::cerr << err << std::endl;
      }
      ImageType2D::Pointer lres = filter->GetOutput();
    } // old code no longer used

    // now copy the filter output to mask (should be more complex in case of overlapping contours)
    ImageType2D::RegionType maskRegion = mask->GetLargestPossibleRegion();
    ImageType2D::RegionType lmaskRegion = lres->GetLargestPossibleRegion();
    itk::ImageRegionIterator<ImageType2D> maskIterator(mask, maskRegion);
    itk::ImageRegionIterator<ImageType2D> lmaskIterator(lres, lmaskRegion);
    while (!maskIterator.IsAtEnd() && !lmaskIterator.IsAtEnd()) {
      if (lmaskIterator.Get() > 0) {
        if (maskIterator.Get() > 0) { // if the mask is already set, we have an overlap and we unset
          maskIterator.Set(0);
        } else {
          maskIterator.Set(1);
        }
      }
      ++maskIterator;
      ++lmaskIterator;
    }
  }
  return mask;
}

template<typename T>
static inline double Lerp(T v0, T v1, T t) {
    return (1 - t)*v0 + t*v1;
}

template<typename T, typename U>
static inline std::vector<T> Quantile(const std::vector<U>& inData, const std::vector<T>& probs) {
    if (inData.empty())
    {
        return std::vector<T>();
    }

    if (1 == inData.size())
    {
        return std::vector<T>(1, inData[0]);
    }

    std::vector<U> data = inData;
    std::sort(data.begin(), data.end());
    std::vector<T> quantiles;

    for (size_t i = 0; i < probs.size(); ++i)
    {
        T poi = Lerp<T>(-0.5, data.size() - 0.5, probs[i]);

        size_t left = std::max(int64_t(std::floor(poi)), int64_t(0));
        size_t right = std::min(int64_t(std::ceil(poi)), int64_t(data.size() - 1));

        T datLeft = data.at(left);
        T datRight = data.at(right);

        T quantile = Lerp<T>(datLeft, datRight, poi - left);

        quantiles.push_back(quantile);
    }

    return quantiles;
}

typedef itk::Image<unsigned short, 3> MaskImageType;
typedef itk::Image<unsigned short, 3> ImageType3D;

typedef itk::Image<float, 3> InternalImageType;
// typedef itk::Image<unsigned char, 3> VisualizingImageType;
typedef itk::Neighborhood<float, 3> NeighborhoodType;
typedef itk::Statistics::DenseFrequencyContainer2 FrequencyContainerType;

typedef itk::Statistics::ScalarImageToCooccurrenceMatrixFilter<ImageType3D> Image2CoOccuranceType;
typedef Image2CoOccuranceType::HistogramType HistogramType;
typedef itk::Statistics::HistogramToTextureFeaturesFilter<HistogramType> Hist2FeaturesType;
typedef ImageType3D::OffsetType OffsetType;
// typedef itk::AddImageFilter<InternalImageType> AddImageFilterType;
// typedef itk::MultiplyImageFilter<InternalImageType> MultiplyImageFilterType;

using LabelType = unsigned short;
using ShapeLabelObjectType = itk::ShapeLabelObject<LabelType, 3>;

std::map<std::string, std::string> calcTextureFeatureImage(OffsetType offset, ImageType3D::Pointer inputImage, ShapeLabelObjectType *labelObject,
                                                           int pixelMinVal, int pixelMaxVal) {
  // Gray Level Co-occurance Matrix Generator
  Image2CoOccuranceType::Pointer glcmGenerator = Image2CoOccuranceType::New();
  glcmGenerator->SetOffset(offset);

  ImageType3D::Pointer mask = ImageType3D::New();
  ImageType3D::RegionType maskRegion = inputImage->GetLargestPossibleRegion();
  mask->SetRegions(maskRegion);
  mask->Allocate();
  mask->FillBuffer(itk::NumericTraits<PixelType>::Zero);
  mask->SetOrigin(inputImage->GetOrigin());
  mask->SetSpacing(inputImage->GetSpacing());
  mask->SetDirection(inputImage->GetDirection());
  for (unsigned int pixelID = 0; pixelID < labelObject->Size(); pixelID++) {
    mask->SetPixel(labelObject->GetIndex(pixelID), 1);
  }

  glcmGenerator->SetMaskImage(mask);
  // glcmGenerator->SetInsidePixelValue(1);  // default value for inside is 1 - so only if our mask has a single value this will work, if we have more label we
  // need to do this for each label...

  glcmGenerator->SetNumberOfBinsPerAxis(16);                    // reasonable number of bins
  glcmGenerator->SetPixelValueMinMax(pixelMinVal, pixelMaxVal); // for input UCHAR pixel type (but we are using unsigned short with a max value of maybe 311)
  Hist2FeaturesType::Pointer featureCalc = Hist2FeaturesType::New();
  // Region Of Interest
  typedef itk::RegionOfInterestImageFilter<ImageType3D, ImageType3D> roiType;
  roiType::Pointer roi = roiType::New();
  roi->SetInput(inputImage);

  /*  InternalImageType::RegionType window;
    InternalImageType::RegionType::SizeType size;
    size.Fill(50);
    window.SetSize(size);

    window.SetIndex(0, 0);
    window.SetIndex(1, 0);
    window.SetIndex(2, 0);*/

  // MaskImageType::RegionType maskRegion = maskImage->GetLargestPossibleRegion();
  roi->SetRegionOfInterest(maskRegion);
  roi->Update();

  glcmGenerator->SetInput(roi->GetOutput());
  glcmGenerator->Update();

  featureCalc->SetInput(glcmGenerator->GetOutput());
  featureCalc->Update();

  std::stringstream buf;
  std::map<std::string, std::string> results;
  buf.str("");
  buf << featureCalc->GetEntropy();
  results.insert(std::pair<std::string, std::string>("tex_entropy", buf.str()));

  buf.str("");
  buf << featureCalc->GetEnergy();
  results.insert(std::pair<std::string, std::string>("tex_energy", buf.str()));

  buf.str("");
  buf << featureCalc->GetCorrelation();
  results.insert(std::pair<std::string, std::string>("tex_correlation", buf.str()));

  buf.str("");
  buf << featureCalc->GetInertia();
  results.insert(std::pair<std::string, std::string>("tex_inertia", buf.str()));

  buf.str("");
  buf << featureCalc->GetHaralickCorrelation();
  results.insert(std::pair<std::string, std::string>("tex_haralick_correlation", buf.str()));

  buf.str("");
  buf << featureCalc->GetInverseDifferenceMoment();
  results.insert(std::pair<std::string, std::string>("tex_inverse_difference_moment", buf.str()));

  buf.str("");
  buf << featureCalc->GetClusterProminence();
  results.insert(std::pair<std::string, std::string>("tex_cluster_prominence", buf.str()));

  buf.str("");
  buf << featureCalc->GetClusterShade();
  results.insert(std::pair<std::string, std::string>("tex_cluster_shade", buf.str()));

  /*  std::cout << "\n Entropy : ";
    std::cout << featureCalc->GetEntropy() << "\n Energy";
    std::cout << featureCalc->GetEnergy() << "\n Correlation";
    std::cout << featureCalc->GetCorrelation() << "\n Inertia";
    std::cout << featureCalc->GetInertia() << "\n HaralickCorrelation";
    std::cout << featureCalc->GetHaralickCorrelation() << "\n InverseDifferenceMoment";
    std::cout << featureCalc->GetInverseDifferenceMoment() << "\nClusterProminence";
    std::cout << featureCalc->GetClusterProminence() << "\nClusterShade";
    std::cout << featureCalc->GetClusterShade(); */

  return results;
}

void computeBiomarkers(Report *report, std::string output_path, std::string imageSeries, std::string labelSeries) {
  typedef itk::GDCMSeriesFileNames NamesGeneratorType;
  NamesGeneratorType::Pointer nameGenerator = NamesGeneratorType::New();

  nameGenerator->SetUseSeriesDetails(false); // we want to use the keys as SeriesInstanceUIDs
  nameGenerator->AddSeriesRestriction("0008|0060");
  nameGenerator->SetRecursive(true);
  nameGenerator->SetDirectory(output_path);

  typedef std::vector<std::string> FileNamesContainer;
  FileNamesContainer fileNames;  // for the label series
  FileNamesContainer fileNames2; // for the image series

  typedef itk::ImageSeriesReader<MaskImageType> MaskReaderType;
  MaskReaderType::Pointer reader = MaskReaderType::New();

  typedef itk::ImageSeriesReader<ImageType3D> ImageReaderType;
  ImageReaderType::Pointer readerImage = ImageReaderType::New();

  typedef itk::GDCMImageIO ImageIOType;
  ImageIOType::Pointer dicomIO = ImageIOType::New();
  dicomIO->LoadPrivateTagsOn();

  ImageIOType::Pointer dicomIOImage = ImageIOType::New();
  dicomIOImage->LoadPrivateTagsOn();

  reader->SetImageIO(dicomIO);
  readerImage->SetImageIO(dicomIOImage);

  fileNames = nameGenerator->GetFileNames(labelSeries);
  reader->SetFileNames(fileNames);

  try {
    reader->Update();
  } catch (itk::ExceptionObject &ex) {
    std::cout << ex << std::endl;
    return;
  }

  fileNames2 = nameGenerator->GetFileNames(imageSeries);
  readerImage->SetFileNames(fileNames2);

  try {
    readerImage->Update();
  } catch (itk::ExceptionObject &ex) {
    std::cout << ex << std::endl;
    return;
  }

  // we should read in the image series as well - we want to compute some biomarkers from that series
  ImageType3D::Pointer image = readerImage->GetOutput();

  using LabelMapType = itk::LabelMap<ShapeLabelObjectType>;

  MaskImageType::Pointer mask = reader->GetOutput();
  // using the above generator we can read in the image and label series again as volumes

  using ConnectedComponentImageFilterType = itk::ConnectedComponentImageFilter<MaskImageType, MaskImageType>;
  using I2LType = itk::LabelImageToShapeLabelMapFilter<MaskImageType, LabelMapType>;

  auto connected = ConnectedComponentImageFilterType::New();
  connected->SetFullyConnected(true); // we want to use 26 connectivity for 3D
  connected->SetInput(mask);
  connected->Update();

  using I2LType = itk::LabelImageToShapeLabelMapFilter<MaskImageType, LabelMapType>;
  auto i2l = I2LType::New();
  i2l->SetInput(connected->GetOutput());
  i2l->SetComputePerimeter(true);
  i2l->SetComputeFeretDiameter(true);
  i2l->SetComputeOrientedBoundingBox(true);
  i2l->Update();

  LabelMapType *labelMap = i2l->GetOutput();

  NeighborhoodType neighborhood;
  neighborhood.SetRadius(1); // 3x3x3
  unsigned int centerIndex = neighborhood.GetCenterNeighborhoodIndex();
  OffsetType offset;

  // Retrieve all attributes
  std::stringstream buf;
  int imageMin = 0;
  int imageMax = 0;
  int imageMean = 0;
  for (unsigned int n = 0; n < labelMap->GetNumberOfLabelObjects(); ++n) {
    report->summary.push_back(std::vector<std::string>());
    ShapeLabelObjectType *labelObject = labelMap->GetNthLabelObject(n); // the label number is the connected component number - not the one label as mask

    std::map<std::string, std::string> *meas = new std::map<std::string, std::string>();

    buf.str("");
    buf << itk::NumericTraits<LabelMapType::LabelType>::PrintType(labelObject->GetLabel());
    meas->insert(std::make_pair("region_number", buf.str()));
    buf.str("");
    buf << "3D connected region: " << itk::NumericTraits<LabelMapType::LabelType>::PrintType(labelObject->GetLabel());
    report->summary[n].push_back(buf.str());
    // what image is this based on?
    report->summary[n].push_back("image: " + imageSeries + ", label: " + labelSeries);

    buf.str("");
    buf << labelObject->GetBoundingBox();
    meas->insert(std::make_pair("boundingbox", buf.str()));
    buf.str(""); // clear the buffer
    buf << "    BoundingBox: " << labelObject->GetBoundingBox();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetNumberOfPixels();
    meas->insert(std::make_pair("number_of_pixel", buf.str()));
    buf.str("");
    buf << "    NumberOfPixels: " << labelObject->GetNumberOfPixels();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPhysicalSize();
    meas->insert(std::make_pair("physical_size", buf.str()));
    buf.str("");
    buf << "    PhysicalSize: " << labelObject->GetPhysicalSize();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetCentroid();
    meas->insert(std::make_pair("centroid", buf.str()));
    buf.str("");
    buf << "    Centroid: " << labelObject->GetCentroid();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetNumberOfPixelsOnBorder();
    meas->insert(std::make_pair("pixel_on_border", buf.str()));
    buf.str("");
    buf << "    NumberOfPixelsOnBorder: " << labelObject->GetNumberOfPixelsOnBorder();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPerimeterOnBorder();
    meas->insert(std::make_pair("perimeter_on_border", buf.str()));
    buf.str("");
    buf << "    PerimeterOnBorder: " << labelObject->GetPerimeterOnBorder();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetFeretDiameter();
    meas->insert(std::make_pair("feret_diameter", buf.str()));
    buf.str("");
    buf << "    FeretDiameter: " << labelObject->GetFeretDiameter();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPrincipalMoments();
    meas->insert(std::make_pair("principal_moments", buf.str()));
    buf.str("");
    buf << "    PrincipalMoments: " << labelObject->GetPrincipalMoments();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPrincipalAxes();
    meas->insert(std::make_pair("principal_axes", buf.str()));
    buf.str("");
    buf << "    PrincipalAxes: " << labelObject->GetPrincipalAxes();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetElongation();
    meas->insert(std::make_pair("elongation", buf.str()));
    buf.str("");
    buf << "    Elongation: " << labelObject->GetElongation();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPerimeter();
    meas->insert(std::make_pair("perimeter", buf.str()));
    buf.str("");
    buf << "    Perimeter: " << labelObject->GetPerimeter();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetRoundness();
    meas->insert(std::make_pair("roundness", buf.str()));
    buf.str("");
    buf << "    Roundness: " << labelObject->GetRoundness();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetEquivalentSphericalRadius();
    meas->insert(std::make_pair("equivalent_spherical_radius", buf.str()));
    buf.str("");
    buf << "    EquivalentSphericalRadius: " << labelObject->GetEquivalentSphericalRadius();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetEquivalentSphericalPerimeter();
    meas->insert(std::make_pair("equivalent_spherical_perimeter", buf.str()));
    buf.str("");
    buf << "    EquivalentSphericalPerimeter: " << labelObject->GetEquivalentSphericalPerimeter();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetEquivalentEllipsoidDiameter();
    meas->insert(std::make_pair("equivalent_ellipsoid_diameter", buf.str()));
    buf.str("");
    buf << "    EquivalentEllipsoidDiameter: " << labelObject->GetEquivalentEllipsoidDiameter();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetFlatness();
    meas->insert(std::make_pair("flatness", buf.str()));
    buf.str("");
    buf << "    Flatness: " << labelObject->GetFlatness();
    report->summary[n].push_back(buf.str());

    buf.str("");
    buf << labelObject->GetPerimeterOnBorderRatio();
    meas->insert(std::make_pair("perimeter_on_border_ratio", buf.str()));
    buf.str("");
    buf << "    PerimeterOnBorderRatio: " << labelObject->GetPerimeterOnBorderRatio();
    report->summary[n].push_back(buf.str());

    // we should check for this labelObject in image what the intensities are
    if (1) {
      double sum = 0.0f;
      int v;
      itk::Index<3U> index;
      std::vector<int> pixelValues;
      for (unsigned int pixelId = 0; pixelId < labelObject->Size(); pixelId++) {
        index = labelObject->GetIndex(pixelId);
        v = image->GetPixel(index);
        if (pixelId == 0) {
          imageMin = v;
          imageMax = v;
        }
        pixelValues.push_back(v);
        sum += v;
        if (v < imageMin)
          imageMin = v;
        if (v > imageMax)
          imageMax = v;
      }
      imageMean = sum / pixelValues.size();
      int median = 0;
      sort(pixelValues.begin(), pixelValues.end());
      int size = pixelValues.size();
      if ((pixelValues.size() % 2) == 0) {
        median = (pixelValues[size / 2 - 1] + pixelValues[size / 2]) / 2;
      } else {
        median = pixelValues[size / 2];
      }
      float stdev = 0.0f;
      double sum2 = 0.0f;
      for (int i = 0; i < pixelValues.size(); i++) {
        sum2 += (pixelValues[i] - imageMean) * (pixelValues[i] - imageMean);
      }
      sum2 /= (pixelValues.size() - 1);
      stdev = std::sqrt(sum2);

      // compute the Q1 and Q3 as well
      auto quartiles = Quantile<double, int>(pixelValues, {0.25, 0.5, 0.75});

      buf.str("");
      buf << "    Intensity in region min: " << imageMin << ", q1: " << quartiles[0] << ", mean: " << imageMean << ", median: " << median
          << ", q3: " << quartiles[2] << ", max: " << imageMax << ", stdev: " << stdev;
      report->summary[n].push_back(buf.str());

      buf.str("");
      buf << quartiles[0];
      meas->insert(std::make_pair("image_intensity_q1", buf.str()));
      // buf.str("");
      // buf << "    Q1 intensity: " << quartiles[0];
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << quartiles[2];
      meas->insert(std::make_pair("image_intensity_q3", buf.str()));
      // buf.str("");
      // buf << "    Q3 intensity: " << quartiles[2];
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << stdev;
      meas->insert(std::make_pair("image_intensity_stdev", buf.str()));
      // buf.str("");
      // buf << "    Stdev intensity: " << stdev;
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << imageMin;
      meas->insert(std::make_pair("image_intensity_min", buf.str()));
      // buf.str("");
      // buf << "    Min intensity: " << imageMin;
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << imageMax;
      meas->insert(std::make_pair("image_intensity_max", buf.str()));
      // buf.str("");
      // buf << "    Max intensity: " << imageMax;
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << imageMean;
      meas->insert(std::make_pair("image_intensity_mean", buf.str()));
      // buf.str("");
      // buf << "    Mean intensity: " << (imageMean);
      // report->summary.push_back(buf.str());

      buf.str("");
      buf << sum;
      meas->insert(std::make_pair("image_intensity_sum", buf.str()));
      buf.str("");
      buf << "    Sum intensity: " << (sum);
      report->summary[n].push_back(buf.str());

      buf.str("");
      buf << median;
      meas->insert(std::make_pair("image_intensity_median", buf.str()));
      // buf.str("");
      // buf << "    Median intensity: " << (median);
      // report->summary.push_back(buf.str());

      // for this labelled object
      for (unsigned int d = 0; d < centerIndex; d++) { // compute this for each d
        offset = neighborhood.GetOffset(d);
        std::map<std::string, std::string> textureFeatures = calcTextureFeatureImage(offset, image, labelObject, imageMin, imageMax);
        // now add these features to the report
        std::stringstream row;
        row.str("");
        row << "    ";
        int counter = 0;
        for (std::map<std::string, std::string>::iterator it = textureFeatures.begin(); it != textureFeatures.end(); ++it) {
          std::stringstream key;
          key << it->first << "_" << std::setfill('0') << std::setw(2) << d;
          meas->insert(std::make_pair(key.str(), it->second));
          row << key.str() << ": " << it->second << " ";
          if ((counter + 1) % 4 == 0) {
            report->summary[n].push_back(row.str());
            row.str("");
            row << "    ";
          }
          counter++;
        }
        if (row.str().size() > 4)
          report->summary[n].push_back(row.str());
      }

      report->measures.push_back(*meas);
      delete(meas);
    }
  }
}

int main(int argc, char *argv[]) {
  setlocale(LC_NUMERIC, "en_US.utf-8");

  boost::posix_time::ptime timeLocal = boost::posix_time::microsec_clock::local_time();
  resultJSON["run_date_time"] = to_simple_string(timeLocal);

  itk::MultiThreaderBase::SetGlobalMaximumNumberOfThreads(4);

  MetaCommand command;
  command.SetAuthor("Hauke Bartsch");
  std::string versionString = std::string("0.0.7.") + boost::replace_all_copy(std::string(__DATE__), " ", ".");
  if (versionString.find("..") != std::string::npos)
    versionString.replace(versionString.find(".."), 2, ".");
  command.SetVersion(versionString.c_str());
  command.SetDate(to_simple_string(timeLocal).c_str());
  command.SetDescription("PR2MASK: Convert presentation state files with polygons to label fields in DICOM format.");
  command.SetCategory("image conversion");
  command.AddField("indir", "Directory with input DICOM image series.", MetaCommand::STRING, true);
  command.AddField("outdir", "Directory for images/, labels/, fused/, and reports/ folder as DICOM. The redcap/ folder contains series folders with output.json files for REDCap imports.", MetaCommand::STRING, true);

  command.SetOption("SeriesName", "n", false, "Select series by series name (if more than one series is present).");
  command.SetOptionLongTag("SeriesName", "seriesname");
  command.AddOptionField("SeriesName", "seriesname", MetaCommand::STRING, false);

  // allow for interpolation between slices (assumes a single object)
  // instead do this in a separate command (MorphologicalContourInterpolation)
  
  command.SetOption(
      "UIDFixed", "u", false,
      "If enabled identifiers are stable - will not change for a given input. This allows image series to overwrite each other - assuming that the PACS "
      "supports this overwrite mode. By default the SeriesInstanceUID and SOPInstanceUID values are generated again every time the processing is done."
      " Set the value dependent on your algorithm and the generate output <AI_version>_01 etc.."
  );
  command.SetOptionLongTag("UIDFixed", "uid-fixed");
  command.AddOptionField("UIDFixed", "value", MetaCommand::STRING, false);

  command.SetOption("Verbose", "v", false, "Print more verbose output");
  command.SetOptionLongTag("Verbose", "verbose");

  command.SetOption("ShiftInPlane11", "s", false, "Shift the polygon coordinates by x-=1 and y-=1 before scanline conversion");
  command.SetOptionLongTag("ShiftInPlane11", "shiftinplane11");
  
  // we should remove all other computations and only produce the mask, no other folders, make -o default
  command.SetOption("NoBiomarker", "o", false, "Do not create biomarker to speed up mask processing");
  command.SetOptionLongTag("NoBiomarker", "nobiomarker");

  // make dilation and erosion optional (default off)
  command.SetOption("DilationErosion", "m", false, "Apply dilation followed by erosion to the created mask to close small holes and gaps");
  command.SetOptionLongTag("DilationErosion", "dilation-erosion");
  command.AddOptionField("DilationErosion", "value", MetaCommand::INT, false, "0");

  command.SetOption("BrightnessContrastLL", "d", false, "Set threshold for brightness / contrast based on cummulative histogram lower limit (percentage dark pixel 0.01).");
  command.SetOptionLongTag("BrightnessContrastLL", "brightness-contrast-ll");
  command.AddOptionField("BrightnessContrastLL", "value", MetaCommand::FLOAT, false);

  command.SetOption("BrightnessContrastUL", "b", false, "Set threshold for brightness / contrast based on cummulative histogram upper limit (percentage bright pixel 0.999).");
  command.SetOptionLongTag("BrightnessContrastUL", "brightness-contrast-ul");
  command.AddOptionField("BrightnessContrastUL", "value", MetaCommand::FLOAT, false);

  command.SetOption("Version", "V", false, "Print version information.");
  command.SetOptionLongTag("Version", "version");

  if (argc == 2 && std::string(argv[1]) == std::string("--version")) {
    fprintf(stdout, "Version: %s\n", versionString.c_str());
    return 0;
  }

  if (!command.Parse(argc, argv)) {
    return 1;
  }

  bool verbose = false;
  if (command.GetOptionWasSet("Verbose"))
    verbose = true;

  shiftinplane11 = false;
  if (command.GetOptionWasSet("ShiftInPlane11"))
     shiftinplane11 = true;

  float brightness_contrast_ll = 0.01;
  float brightness_contrast_ul = 0.999;
  float brightnesscontrast_ll = brightness_contrast_ll;
  float brightnesscontrast_ul = brightness_contrast_ul;
  if (command.GetOptionWasSet("BrightnessContrastLL")) {
    brightnesscontrast_ll = command.GetValueAsFloat("BrightnessContrastLL", "value");
    if (brightnesscontrast_ll < 0 || brightnesscontrast_ll > 1.0) {
      fprintf(stdout, "Warning: lower brightness values not between 0 and 1. Adjusted to 0.01.\n");
      brightnesscontrast_ll = 0.01;
    }
  }
  if (command.GetOptionWasSet("BrightnessContrastUL")) {
    brightnesscontrast_ul = command.GetValueAsFloat("BrightnessContrastUL", "value");
    if (brightnesscontrast_ul < 0 || brightnesscontrast_ul > 1.0) {
      fprintf(stdout, "Warning: upper brightness values not between 0 and 1. Adjusted to 0.999.\n");
      brightnesscontrast_ul = 0.999;
    }
  }
  if (brightnesscontrast_ul < brightnesscontrast_ll) {
    float tmp = brightnesscontrast_ll;
    brightnesscontrast_ll = brightnesscontrast_ul;
    brightnesscontrast_ul = tmp;
  }
  brightness_contrast_ll = brightnesscontrast_ll;
  brightness_contrast_ul = brightnesscontrast_ul;
  if (verbose) {
    fprintf(stdout, "create report with brightness/contrast setting %.03f %.03f\n", brightness_contrast_ll, brightness_contrast_ul);
  }

  bool biomarker = true;
  if (command.GetOptionWasSet("NoBiomarker"))
    biomarker = false;

  std::string uidFixedFlag = "";
  if (command.GetOptionWasSet("UIDFixed"))
    uidFixedFlag = command.GetValueAsString("UIDFixed", "value");

  int dilationErosionValue = 0;
  if (command.GetOptionWasSet("DilationErosion")) {
    dilationErosionValue = command.GetValueAsInt("DilationErosion", "value");
    if (dilationErosionValue < 1) {
      dilationErosionValue = 0;
    }
  }

  bool seriesIdentifierFlag = false;
  std::string input = command.GetValueAsString("indir");
  std::string output = command.GetValueAsString("outdir");

  if (input.size() == 0 || output.size() == 0) {
    return 1;
  }

  if (command.GetOptionWasSet("SeriesName"))
    seriesIdentifierFlag = true;

  std::string seriesName = command.GetValueAsString("SeriesName", "seriesname");

  // store information in the result json file
  resultJSON["command_line"] = json::array();
  for (int i = 0; i < argc; i++) {
    resultJSON["command_line"].push_back(std::string(argv[i]));
  }

  // to read the PR images we need another ReaderType, they are not images
  // lets call a function that will give us back the polygon information we need to process
  // the image data
  std::vector<Polygon> storage;
  std::map<std::string, SOPInstanceUIDInformation> SOPInstanceUID2SeriesInstanceUID;
  // TODO: check if input points to a real location
  if (!itksys::SystemTools::FileIsDirectory(input.c_str())) {
    fprintf(stderr, "Error: could not find input directory: \"%s\"\n", input.c_str());
    exit(-1);
  }

  parseForPolygons(input, &storage, &SOPInstanceUID2SeriesInstanceUID, verbose);
  if (storage.size() == 0) {
    fprintf(stderr, "\033[0;31mError\033[0m: No presentation state [PS] files found that contain polylines.\n");
    exit(-1);
  }

  auto first_element = SOPInstanceUID2SeriesInstanceUID.begin();
  auto pos = SOPInstanceUID2SeriesInstanceUID.find(first_element->first);
  // we would like to add to storage the ReferencedSeriesInstanceUID's, (we only get the ReferencedSOPInstanceUID above)
  int goodStorage = 0;
  for (int i = 0; i < storage.size(); i++) {
    bool found = false;
    for (auto pos = SOPInstanceUID2SeriesInstanceUID.begin(); pos != SOPInstanceUID2SeriesInstanceUID.end(); pos++) {
      if (pos->first == storage[i].ReferencedSOPInstanceUID) {
        storage[i].ReferencedSeriesInstanceUID = pos->second.SeriesInstanceUID;
        found = true;
        goodStorage++;
        break;
      }
    }
    if (!found && verbose) {
      fprintf(stderr, "\033[0;31mWarning\033[0m: Unknown SOPInstanceUID: \"%s\" in\n         %s\n", storage[i].ReferencedSOPInstanceUID.c_str(),
              storage[i].Filename.c_str());
    }
  }
  if (verbose)
    fprintf(stdout, "We could identify the referenced series for %d/%lu polylines.\n", goodStorage, storage.size());
  if (goodStorage == 0) {
    fprintf(stderr, "\033[0;31mError\033[0m: None of the presentation state files contained a polyline referencing a known MRI file.\n");
    exit(-1);
  }

  // only keep the last PR by series based on ContributionDateTime
  keepOnlyLast(&storage);
  if (verbose)
    fprintf(stdout, "After removing older presentation state objects we have %lu remaining polylines.\n", storage.size());

  // loop over storage and append to resultJSON
  resultJSON["POLYLINES"] = json::array();
  for (int i = 0; i < storage.size(); i++) {
    auto entry = json::object();
    entry["ReferencedSOPInstanceUID"] = storage[i].ReferencedSOPInstanceUID;
    entry["Coordinates"] = storage[i].coords;
    entry["Filename"] = storage[i].Filename;
    entry["StudyInstanceUID"] = storage[i].StudyInstanceUID;
    entry["SeriesInstanceUID"] = storage[i].SeriesInstanceUID;
    entry["ReferencedSeriesInstanceUID"] = storage[i].ReferencedSeriesInstanceUID;
    entry["ContributionDateTime"] = storage[i].ContributionDateTime;
    entry["CoordinatesFrom"] = storage[i].extractedFrom;

    std::string a = storage[i].UnformattedTextValue;
    stripUnicode(a);
    entry["UnformattedTextValue"] = a; // these might contain non UTF-8 characters, so we remove anything unicode
    resultJSON["POLYLINES"].push_back(entry);
  }

  typedef itk::ImageSeriesReader<ImageType> ReaderType;
  ReaderType::Pointer reader = ReaderType::New();

  typedef itk::Image<unsigned char, 3> MaskImageType;
  typedef itk::Image<unsigned char, 2> MaskSliceImageType;

  typedef itk::GDCMImageIO ImageIOType;
  ImageIOType::Pointer dicomIO = ImageIOType::New();
  dicomIO->LoadPrivateTagsOn();
  dicomIO->LoadSequencesOn();

  reader->SetImageIO(dicomIO);

  typedef itk::GDCMSeriesFileNames NamesGeneratorType;
  NamesGeneratorType::Pointer nameGenerator = NamesGeneratorType::New();

  nameGenerator->SetUseSeriesDetails(false); // we want to use the keys as SeriesInstanceUIDs
  nameGenerator->AddSeriesRestriction("0008|0060");
  nameGenerator->SetRecursive(true);
  nameGenerator->SetDirectory(input);

  try {
    typedef std::vector<std::string> SeriesIdContainer;

    const SeriesIdContainer &seriesUID = nameGenerator->GetSeriesUIDs();

    SeriesIdContainer::const_iterator seriesItr = seriesUID.begin();
    SeriesIdContainer::const_iterator seriesEnd = seriesUID.end();
    /*while (seriesItr != seriesEnd) {
      std::cout << "Found DICOM Series: ";
      std::cout << std::endl;
      std::cout << "  " << seriesItr->c_str() << std::endl;
      ++seriesItr;
    }*/

    std::string seriesIdentifier;
    std::string PatientName("");
    std::string PatientID("");
    std::string StudyDate("");
    std::string StudyTime("");
    std::string ReferringPhysician("");
    std::string AccessionNumber("");
    std::string StudyID("");
    std::string SliceLocation("");
    std::string InstanceNumber("");

    SeriesIdContainer runThese;
    if (seriesIdentifierFlag) { // If no optional series identifier
      runThese.push_back(seriesName);
    } else {
      seriesItr = seriesUID.begin();
      seriesEnd = seriesUID.end();
      while (seriesItr != seriesEnd) {
        runThese.push_back(seriesItr->c_str());
        ++seriesItr;
      }
    }

    seriesItr = runThese.begin();
    seriesEnd = runThese.end();
    while (seriesItr != seriesEnd) {
      seriesIdentifier = seriesItr->c_str();
      ++seriesItr;
      // do we have this seriesIdentifier in storage? What polygons are part of that?
      bool doSomething = false;
      for (int i = 0; i < storage.size(); i++) { // not just the first key, we need all keys
        if (storage[i].ReferencedSeriesInstanceUID == seriesIdentifier) {
          doSomething = true;
        }
      }
      if (!doSomething)
        continue;

      if (verbose) {
        std::cout << "Processing series: " << std::endl;
        std::cout << "  " << seriesIdentifier << std::endl;
      }

      typedef std::vector<std::string> FileNamesContainer;
      FileNamesContainer fileNames;

      std::string StudyInstanceUID(""); // keep track of the current StudyInstanceUID

      fileNames = nameGenerator->GetFileNames(seriesIdentifier);
      // we should check now if any of these files SOPInstanceUID appears in our array of polylines (storage)
      // read the images one by one
      if (1) {
        // set as soon as we know what the previous SeriesInstanceUID was
        std::string newSeriesInstanceUID(""); // we can use seriesIdentifier here, set it only once

        // now store the slice as a new series
        std::string newFusedSeriesInstanceUID("");

        // keep the SeriesDescription around so we can use it later
        std::string SeriesDescription;

        // remember the last SOPInstanceUID from the list of images
        std::string SOPInstanceUID;

        // we need to reset some attributes because they are stack specific
        PatientName = "";
        PatientID = "";
        ReferringPhysician = "";
        StudyDate = "";
        StudyTime = "";
        AccessionNumber = "";
        StudyID = "";

        // if we need to interpolate we should create a 3D mask in the next loop, 
        // interpolate after the loop and overwrite the files again.
        // Maybe better to have 2 loops, one where we create a 3D volume and another
        // where we export fused images etc..
        //    https://insight-journal.org/browse/publication/977

        boost::posix_time::ptime timeLocal = boost::posix_time::second_clock::local_time();
        char dateOfReport[9];
        int year = timeLocal.date().year();
        int month = timeLocal.date().month();
        int day = timeLocal.date().day();
        snprintf(dateOfReport, 9, "%04d%02d%02d", year, month, day);
        std::string DateOfSecondaryCapture = std::string(dateOfReport);
        // std::to_string(timeLocal.date().year()) + std::to_string(timeLocal.date().month()) + std::to_string(timeLocal.date().day());
        char timeOfReport[7];
        snprintf(timeOfReport, 7, "%02d%02d%02d", (int)(timeLocal.time_of_day().hours()), (int)(timeLocal.time_of_day().minutes()),
                (int)(timeLocal.time_of_day().seconds()));
        std::string TimeOfSecondaryCapture = std::string(timeOfReport);
        //    std::to_string(timeLocal.time_of_day().hours()) + std::to_string(timeLocal.time_of_day().minutes()) + std::to_string(timeLocal.time_of_day().seconds());

        //  loop over all files in this series (are these files sorted by slice location?)
        for (int sliceNr = 0; sliceNr < fileNames.size(); sliceNr++) {
          // using ImageType2D = itk::Image<PixelType, 2>;
          typedef itk::ImageFileReader<ImageType2D> Reader2DType;
          typedef itk::ImageFileWriter<ImageType2D> Writer2DType;
          Reader2DType::Pointer r = Reader2DType::New();
          Writer2DType::Pointer w = Writer2DType::New();
          typedef itk::GDCMImageIO ImageIOType;
          ImageIOType::Pointer dicomIO = ImageIOType::New();
          dicomIO->LoadPrivateTagsOn();
          dicomIO->KeepOriginalUIDOn();
          // we need to find out what for this image the ReferencedSOPInstanceUID is
          // only draw the contour on that image

          r->SetImageIO(dicomIO);
          r->SetFileName(fileNames[sliceNr]);
          try {
            r->Update();
          } catch (itk::ExceptionObject &err) {
            std::cerr << "ExceptionObject caught !" << std::endl;
            std::cerr << err << std::endl;
            return EXIT_FAILURE;
          }
          // now changed the slice we are importing
          ImageType2D::Pointer im2change = r->GetOutput();

          // get some meta-data from the opened file (find out what polygons are relevant)
          typedef itk::MetaDataDictionary DictionaryType;
          itk::MetaDataDictionary &dictionary = r->GetOutput()->GetMetaDataDictionary();

          // DictionaryType &dictionary = dicomIO->GetMetaDataDictionary();
          std::string SeriesInstanceUID;
          SOPInstanceUID = std::string("");
          std::string seriesNumber;
          itk::ExposeMetaData<std::string>(dictionary, "0020|000e", SeriesInstanceUID);
          itk::ExposeMetaData<std::string>(dictionary, "0008|0018", SOPInstanceUID);
          itk::ExposeMetaData<std::string>(dictionary, "0020|0011", seriesNumber);
          itk::ExposeMetaData<std::string>(dictionary, "0020|000d", StudyInstanceUID);
          itk::ExposeMetaData<std::string>(dictionary, "0008|103e", SeriesDescription);
          itk::ExposeMetaData<std::string>(dictionary, "0020|1041", SliceLocation);
          itk::ExposeMetaData<std::string>(dictionary, "0020|0013", InstanceNumber);

          // make a copy of this image series in the output/images/ folder
          if (1) {
            w->SetInput(im2change);
            // we should have a folder for each image series
            boost::filesystem::path p(fileNames[sliceNr]);
            boost::filesystem::path p_out = output + boost::filesystem::path::preferred_separator + "images" + boost::filesystem::path::preferred_separator +
                                            seriesIdentifier + boost::filesystem::path::preferred_separator + p.filename().c_str();
            if (p_out.extension() != ".dcm") {
              p_out += ".dcm";
            }

            if (!itksys::SystemTools::FileIsDirectory(p_out.parent_path().c_str())) {
              // create the output directory
              if (!create_directories(p_out.parent_path())) {
                std::cerr << "Could not create the output directory " << p_out.parent_path() << std::endl;
              }
            }
            w->SetFileName(p_out.c_str());
            w->SetImageIO(dicomIO);

            try {
              w->Update();
            } catch (itk::ExceptionObject &err) {
              std::cerr << "ExceptionObject caught !" << std::endl;
              std::cerr << err << std::endl;
              return EXIT_FAILURE;
            }
          }

          if (PatientName == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0010|0010", PatientName);
          }
          if (PatientID == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0010|0020", PatientID);
          }
          if (ReferringPhysician == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0008|0090", ReferringPhysician);
          }
          if (StudyDate == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0008|0020", StudyDate);
          }
          if (StudyTime == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0008|0030", StudyTime);
          }
          if (AccessionNumber == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0008|0050", AccessionNumber);
          }
          if (StudyID == "") {
            itk::ExposeMetaData<std::string>(dictionary, "0020|0010", StudyID);
          }

          if (uidFixedFlag.size() > 0) { // this flag is a string that should be used to make the derived ids unique
            // std::string derivedSeriesInstanceUID(seriesIdentifier);
            // we want to use the hash of a string that depends on:
            //  - the input series
            //  - a string provided by the user like <version of AI>
            //  - a string for the artifact that we create here (.1)
            std::string str_to_hash = seriesIdentifier + uidFixedFlag + ".1";
            newSeriesInstanceUID = get_new_uuid(str_to_hash);
            //std::hash<std::string> hasher; // this might be operating system (library) specific, its not md5 or sha1, maybe not use this one.
            //std::size_t hash = hasher(str_to_hash);
            // fix any leading zero in the hash (simply add 1)
            // str_hash = std::string("1.3.6.1.4.1.45037") + std::string(".1") + str_hash;
            // newSeriesInstanceUID = str_hash.substr(0, 64);

            /*std::string endString = ".1";
            if (derivedSeriesInstanceUID.substr(derivedSeriesInstanceUID.size() - 2, 2) == ".1")
              endString = ".2";

            // change it so that we end up with a new series instance uid - always in the same way, always at most 64 characters in length
            derivedSeriesInstanceUID = derivedSeriesInstanceUID.substr(0, 64 - 3) + endString;
            newSeriesInstanceUID = derivedSeriesInstanceUID; */
          } else {
            if (newSeriesInstanceUID == "") {
              gdcm::UIDGenerator uid;
              uid.SetRoot("1.3.6.1.4.1.45037");
              newSeriesInstanceUID = std::string(uid.Generate());
            } // keep reusing else
          }

          // lookup the correct polygon, we need a loop over multiple polygons we also need
          // outer and inner rings to represent holes. Not something we can get from PACS :-(
          std::vector<int> polyIds;
          for (int i = 0; i < storage.size(); i++) {
            if (storage[i].ReferencedSOPInstanceUID == SOPInstanceUID) {
              // for this slice we should treat this polygon
              // Issue might be that each poly has its own ContributionDateTime.
              // We should use only one of these, the one with the latest contribution date time.
              // Keep them if they have the same ContributionDateTime. Maybe best if we filter storage.
              polyIds.push_back(i);

              // add the SliceLocation back to resultJSON["POLYLINES"]
              for (auto& [key, val] : resultJSON["POLYLINES"].items()) {
                if (val["ReferencedSOPInstanceUID"].get<std::string>() == SOPInstanceUID) {
                  val["SliceLocation"] = SliceLocation;
                  val["InstanceNumber"] = boost::algorithm::trim_copy(InstanceNumber);
                }
              }
            }
          }
          // using InputPolylineType = itk::PolyLineParametricPath<2>;
          // InputPolylineType::Pointer inputPolyline = InputPolylineType::New();
          // using InputFilterType = itk::PolylineMask2DImageFilter<ImageType2D, InputPolylineType, ImageType2D>;
          // InputFilterType::Pointer filter = InputFilterType::New();
          ImageType2D::Pointer maskFromPolys;
          if (polyIds.size() > 0) {
            maskFromPolys = createMaskFromStorage(im2change, polyIds, storage);
            // once we have masks we want to save a fused image series (masks ontop of im2change)

          } else { // without polygon just return an empty image
            // fill the input image with 1 (label)
            im2change->FillBuffer(itk::NumericTraits<PixelType>::Zero);
          }

          // InputImageType::Pointer inputImage = reader->GetOutput();
          ImageType2D::RegionType region;
          region = im2change->GetBufferedRegion();
          ImageType2D::SizeType size = region.GetSize();
          // std::cout << "size is: " << size[0] << " " << size[1] << std::endl;

          unsigned int bla = sizeof(ImageType2D::PixelType);
          ImageType2D::PixelContainer *container;
          container = im2change->GetPixelContainer();
          container->SetContainerManageMemory(false);
          ImageType2D::PixelType *buffer2 = container->GetBufferPointer();
          if (1) {
            ImageType2D::Pointer nImage;
            if (polyIds.size() > 0) {
              ImageType2D::PixelContainer *container2;
              container2 = maskFromPolys->GetPixelContainer();
              ImageType2D::PixelType *buffer3 = container2->GetBufferPointer();
              memcpy(buffer2, &(buffer3[0]), size[0] * size[1] * bla);
            }
          }
          if (0) {
            if (polyIds.size() > 0) {
              using PasteFilterType = itk::PasteImageFilter<ImageType2D>;
              auto pastefilter = PasteFilterType::New();
              pastefilter->SetSourceImage(maskFromPolys);
              pastefilter->SetDestinationImage(im2change);

              ImageType2D::RegionType sourceRegion = maskFromPolys->GetLargestPossibleRegion();
              ImageType2D::RegionType destRegion = im2change->GetLargestPossibleRegion();
              ImageType2D::RegionType intersection = sourceRegion;
              intersection.Crop(destRegion);

              pastefilter->SetSourceRegion(intersection);            
              pastefilter->SetDestinationIndex(intersection.GetIndex());
              pastefilter->Update();
            }
          }
          // dilate and erode the im2change (mask) (would be better if we do this in 3D)
          ImageType2D::Pointer cleanMask = im2change;
          if (dilationErosionValue > 0) {
            //if (verbose) {
            //  std::cout << "  Applying dilation and erosion with value: " << dilationErosionValue << std::endl;
            //}
            using StructuringElementType = itk::BinaryBallStructuringElement<PixelType, 2>;
            using ErodeFilterType = itk::BinaryErodeImageFilter<ImageType2D, ImageType2D, StructuringElementType>;
            using DilateFilterType = itk::BinaryDilateImageFilter<ImageType2D, ImageType2D, StructuringElementType>;
            DilateFilterType::Pointer binaryDilate = DilateFilterType::New();
            ErodeFilterType::Pointer binaryErode = ErodeFilterType::New();

            StructuringElementType structuringElement;
            structuringElement.SetRadius(dilationErosionValue); // 3x3 structuring element, should be 1 if smoothing is done
            structuringElement.CreateStructuringElement();
            binaryDilate->SetKernel(structuringElement);
            binaryErode->SetKernel(structuringElement);
            binaryErode->SetForegroundValue(1);
            binaryErode->SetBackgroundValue(0);
            binaryDilate->SetForegroundValue(1);
            binaryDilate->SetBackgroundValue(0);
            binaryDilate->SetInput(im2change);
            binaryErode->SetInput(binaryDilate->GetOutput());
            binaryDilate->SetDilateValue(1);
            binaryErode->SetErodeValue(1);

            try {
              binaryErode->Update();
            } catch (itk::ExceptionObject &err) {
              std::cerr << "ExceptionObject caught !" << std::endl;
              std::cerr << err << std::endl;
              return EXIT_FAILURE;
            }
            cleanMask = binaryErode->GetOutput();
          } //else {
            //if (verbose) {
            //  std::cout << "  No dilation and erosion applied." << std::endl;
            //}
          //}
          // per slice we should compute volumes here
          float intersliceThickness = 0;

          // create a fused image using the mask in binaryErode->GetOutput()
          if (1) {
            // isn't this be done by imageAndMask2Fused? Can we disable it here? We just want the mask volume on its own in the mask output folder
            if (uidFixedFlag.size() > 0) {
              /*
              std::string derivedFusedSeriesInstanceUID(seriesIdentifier);
              std::string endString = ".3";
              if (derivedFusedSeriesInstanceUID.substr(derivedFusedSeriesInstanceUID.size() - 2, 2) == ".3")
                endString = ".4";

              // change it so that we end up with a new series instance uid - always in the same way, always at most 64 characters in length
              derivedFusedSeriesInstanceUID = derivedFusedSeriesInstanceUID.substr(0, 64 - 3) + endString;
              newFusedSeriesInstanceUID = derivedFusedSeriesInstanceUID;
              */

              std::string str_to_hash = seriesIdentifier + uidFixedFlag + ".3";
              newFusedSeriesInstanceUID = get_new_uuid(str_to_hash);
            } else { // we can only do this once!!! not in a loop for each slice
              if (newFusedSeriesInstanceUID == "") {
                gdcm::UIDGenerator uid;
                uid.SetRoot("1.3.6.1.4.1.45037");
                newFusedSeriesInstanceUID = std::string(uid.Generate());
              }
            }

            std::string newFusedSOPInstanceUID("");
            if (uidFixedFlag.size() > 0) {
              /*
              std::string derivedFusedSOPInstanceUID(SOPInstanceUID);
              std::string endString = ".4";
              if (derivedFusedSOPInstanceUID.substr(derivedFusedSOPInstanceUID.size() - 2, 2) == ".4")
                endString = ".5";

              // change it so that we end up with a new series instance uid - always in the same way, always at most 64 characters in length
              derivedFusedSOPInstanceUID = derivedFusedSOPInstanceUID.substr(0, 64 - 3) + endString;
              newFusedSOPInstanceUID = derivedFusedSOPInstanceUID;
              */
              std::string str_to_hash = SOPInstanceUID + uidFixedFlag + ".4";
              newFusedSOPInstanceUID = get_new_uuid(str_to_hash);
            } else {
              gdcm::UIDGenerator uid;
              uid.SetRoot("1.3.6.1.4.1.45037");
              newFusedSOPInstanceUID = std::string(uid.Generate());
            }

            boost::filesystem::path p(fileNames[sliceNr]);
            boost::filesystem::path p_out = output + boost::filesystem::path::preferred_separator + "fused" + boost::filesystem::path::preferred_separator +
                                            newFusedSeriesInstanceUID + boost::filesystem::path::preferred_separator + p.filename().c_str();
            // add .dcm only if not already present
            if (p_out.extension() != ".dcm") {
              p_out += ".dcm";
            }
            if (!itksys::SystemTools::FileIsDirectory(p_out.parent_path().c_str())) {
              // create the output directory
              create_directories(p_out.parent_path());
            }
            // it would be cool to add a filtered version of the labels as well, but that works only for a single label...  or?
            writeSecondaryCapture(cleanMask, fileNames[sliceNr], std::string(p_out.c_str()), uidFixedFlag, newFusedSeriesInstanceUID,
                                  newFusedSOPInstanceUID, verbose, brightness_contrast_ll, brightness_contrast_ul);
            // here is a good place to extract some measures from the masked image (mean, min, max, median, sum, intensity, histogram?)
          }

          // copy the values back to the im2change buffer
          // ImageType2D::Pointer cleanMask = cleanMask;
          if (1) {
            ImageType2D::PixelContainer *container3;
            container3 = cleanMask->GetPixelContainer();
            ImageType2D::PixelType *buffer4 = container3->GetBufferPointer();
            memcpy(buffer2, &(buffer4[0]), size[0] * size[1] * bla);
          }
          if (0) {
            using PasteFilterType = itk::PasteImageFilter<ImageType2D>;
            auto pastefilter2 = PasteFilterType::New();
            pastefilter2->SetSourceImage(cleanMask);
            pastefilter2->SetDestinationImage(im2change);

            // Compute intersection correctly
            ImageType2D::RegionType sourceRegion = cleanMask->GetLargestPossibleRegion();
            ImageType2D::RegionType destRegion   = im2change->GetLargestPossibleRegion();
            ImageType2D::RegionType intersection = sourceRegion;
            intersection.Crop(destRegion);

            pastefilter2->SetSourceRegion(intersection);
            pastefilter2->SetDestinationIndex(intersection.GetIndex());
            pastefilter2->Update();
          }
          // now change something to make a new copy of that file
          int newSeriesNumber = 1000 + atoi(seriesNumber.c_str()) + 1;
          std::string newSOPInstanceUID = std::string("");
          if (uidFixedFlag.size() > 0) {
            newSOPInstanceUID = SOPInstanceUID;
            // fprintf(stderr, "old SOPInstanceUID: %s\n", newSOPInstanceUID.c_str());
            //  end
            std::string endString = ".1";
            if (newSOPInstanceUID.substr(newSOPInstanceUID.size() - 2, 2) == ".1")
              endString = ".2";
            newSOPInstanceUID = newSOPInstanceUID.substr(0, 64 - 3) + endString;
            // fprintf(stderr, "new SOPInstanceUID: %s\n", newSOPInstanceUID.c_str());
          } else {
            gdcm::UIDGenerator uid;
            uid.SetRoot("1.3.6.1.4.1.45037");
            newSOPInstanceUID = uid.Generate();
          }

          dicomIO->KeepOriginalUIDOn();
          itk::MetaDataDictionary &dictionarySlice = r->GetOutput()->GetMetaDataDictionary();
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|0011", std::to_string(newSeriesNumber));
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|0018", newSOPInstanceUID);
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0020|000e", newSeriesInstanceUID);

          // set the series description (max 64 characters)
          if (SeriesDescription != "")
            SeriesDescription += " ";
          std::string newSeriesDescription = SeriesDescription + "(mask)";
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|103e", newSeriesDescription.substr(0, 64));
          // set window center and window width
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0028|1050", std::to_string(0.5));
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0028|1051", std::to_string(1));

          // software versions
          std::string software_version = "";
          // we don't want to use the software version from the original file
          //itk::ExposeMetaData<std::string>(dictionary, "0018|1020", software_version);
          //if (software_version.length() > 0) {
          //  software_version += "\\";
          //}
          software_version += std::string("pr2mask ") + versionString;
          if (uidFixedFlag.length() > 0) {
            software_version += "\\" + std::string(uidFixedFlag);
          }
          // if we have a VERSION environment variable add that as well
          const char* env_version = std::getenv("VERSION");
          if (env_version) {
            software_version += "\\" + std::string(env_version);
          }

          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0018|1020", software_version);
          // anon.Replace(gdcm::Tag(0x0018, 0x1020), v.c_str());

          // we should get the time and date only once and use it for all slices
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|0023", DateOfSecondaryCapture.c_str());
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|0033", TimeOfSecondaryCapture.c_str());

          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|0008", "DERIVED\\SECONDARY\\MASK");
          //     gdcm::Attribute<0x0008, 0x2111> at1; // Derivative Description
          itk::EncapsulateMetaData<std::string>(dictionarySlice, "0008|2111", "MASK");

            // This does not work, 0008,9215 is not in the output DICOM, its silently ignored
          //  itk::MetaDataDictionary groupDictionary;
          //  itk::EncapsulateMetaData<std::string>(groupDictionary, "0008|0100", "113076");
          //  itk::EncapsulateMetaData<std::string>(groupDictionary, "0008|0102", "DCM");
          //  itk::EncapsulateMetaData<std::string>(groupDictionary, "0008|0104", "Segmentation");
          //  std::vector<itk::MetaDataDictionary> derivationSequence;
          //  derivationSequence.push_back(groupDictionary);
          //  itk::EncapsulateMetaData<std::vector<itk::MetaDataDictionary>>(dictionarySlice, "0008|9215", derivationSequence);

          w->SetInput(im2change);
          // create the output filename
          // we should have a folder for each image series
          boost::filesystem::path p(fileNames[sliceNr]);
          boost::filesystem::path p_out = output + boost::filesystem::path::preferred_separator + "labels" + boost::filesystem::path::preferred_separator +
                                          newSeriesInstanceUID.c_str() + boost::filesystem::path::preferred_separator + p.filename().c_str();
          if (p_out.extension() != ".dcm") {
            p_out += ".dcm";
          }

          if (!itksys::SystemTools::FileIsDirectory(p_out.parent_path().c_str())) {
            // fprintf(stderr, "create directory with name: \"%s\" for newSeriesInstanceUID: \"%s\"\n", p_out.c_str(), newSeriesInstanceUID.c_str());
            create_directories(p_out.parent_path());
          }
          w->SetFileName(p_out.c_str());
          w->SetImageIO(dicomIO);

          if (verbose) {
            fprintf(stdout, "write: %s with %s %s\n", p_out.c_str(), newSOPInstanceUID.c_str(), newSeriesInstanceUID.c_str());
          }

          try {
            w->Update();
          } catch (itk::ExceptionObject &err) {
            std::cerr << "ExceptionObject caught !" << std::endl;
            std::cerr << err << std::endl;
            return EXIT_FAILURE;
          }
          // example: ./Modules/Filtering/ImageIntensity/test/itkPolylineMask2DImageFilterTest.cxx
        }
        // we should remember this mapping in a csv file
        boost::filesystem::path csv_out = output + boost::filesystem::path::preferred_separator + "data.csv";
        if (!itksys::SystemTools::FileIsDirectory(csv_out.parent_path().c_str())) {
          create_directories(csv_out.parent_path());
        }
        if (!boost::filesystem::exists(csv_out)) {
          FILE *fp = fopen(csv_out.c_str(), "a");
          fprintf(fp, "ImageSeriesInstanceUID,LabelSeriesInstanceUID\n");
          fclose(fp);
        }
        FILE *fp = fopen(csv_out.c_str(), "a");
        fprintf(fp, "\"images/%s\",\"labels/%s\"\n", seriesIdentifier.c_str(), newSeriesInstanceUID.c_str());
        fclose(fp);


        // create a report for this series as well
        Report *report = getDefaultReportStruct();
        report->summary = {{"Research PACS Report " + to_simple_string(timeLocal)}};
        // report->summary.push_back(resultJSON["wall_time"]);
        report->StudyInstanceUID = StudyInstanceUID; // but use a new series and SOPInstanceUID generated by getDefaultReportStruct
        report->PatientName = PatientName;
        report->PatientID = PatientID;
        report->StudyDate = StudyDate;
        report->StudyTime = StudyTime;
        report->AccessionNumber = AccessionNumber;
        report->StudyID = StudyID;
        report->SeriesDescription = SeriesDescription + " (report)";
        report->ReferringPhysician = ReferringPhysician;

        // TODO: in case we do uid-fixed we would need to create the same report SOPInstanceUID and SeriesInstanceUID
        if (uidFixedFlag.size() > 0) {
          std::string derivedSeriesInstanceUID(seriesIdentifier);
          std::string endString = ".7";
          if (derivedSeriesInstanceUID.substr(derivedSeriesInstanceUID.size() - 2, 2) == ".7")
            endString = ".8";
          // change it so that we end up with a new series instance uid - always in the same way, always at most 64 characters in length
          derivedSeriesInstanceUID = derivedSeriesInstanceUID.substr(0, 64 - 3) + endString;
          report->SeriesInstanceUID = derivedSeriesInstanceUID;

          std::string newSOPInstanceUID = SOPInstanceUID;
          if (newSOPInstanceUID.substr(newSOPInstanceUID.size() - 2, 2) == ".7")
            endString = ".8";
          report->SOPInstanceUID = newSOPInstanceUID.substr(0, 64 - 3) + endString;
        }

        // we got the label as a mask stored in the labels folder, read, convert to label and create summary statistics
        if (verbose && biomarker)
          fprintf(stdout, "compute biomarkers...\n");
        if (biomarker)
          computeBiomarkers(report, output, seriesIdentifier, newSeriesInstanceUID);
        
        int key_fact = 0;
        for (int i = 0; i < report->measures.size(); i++) {
          auto it = report->measures[i].find("physical_size");
          if (it != report->measures[i].end())
            key_fact += std::stof(it->second);
        }
        report->key_fact = std::to_string(key_fact);
        report->key_unit = std::string("mm^3");

        if (biomarker) {
          // overwrite some report values
          boost::filesystem::path p_out = output + boost::filesystem::path::preferred_separator + "reports" + boost::filesystem::path::preferred_separator +
                                          newSeriesInstanceUID.c_str();
          if (p_out.extension() != ".dcm") {
            p_out += ".dcm";
          }
          if (!itksys::SystemTools::FileIsDirectory(p_out.parent_path().c_str())) {
            // fprintf(stderr, "create directory with name: \"%s\" for newSeriesInstanceUID: \"%s\"\n", p_out.c_str(), newSeriesInstanceUID.c_str());
            create_directories(p_out.parent_path());
          }
          report->filename = std::string(p_out.c_str());
          saveReport(report);
        }
        // add measures to json output
        resultJSON["measures"] = report->measures;

        // produce a REDCap friendly output format for the measures
        json redcap = json::array();
        for (int i = 0; i < report->measures.size(); i++) {
          auto m = report->measures[i];
          // go through all the entries in that map
          for (std::map<std::string, std::string>::iterator iter = m.begin(); iter != m.end(); ++iter) {
            std::string key = iter->first;
            std::string value = iter->second;
            json a = json::object();
            a["record_id"] = PatientID;
            std::string ref = ReferringPhysician;
            std::string startString("EventName:");
            if (ref.find(startString) == 0) {
              ref = ref.substr(startString.length());
            }
            a["redcap_event_name"] = ref;
            a["value"] = value;
            a["field_name"] = key;
            a["redcap_repeat_instrument"] = "pr2mask";
            a["redcap_repeat_instance"] = std::to_string(i + 1); // start counting with 1 for redcap
            redcap.push_back(a);
          }
        }

        boost::filesystem::path output_out = output + boost::filesystem::path::preferred_separator + "redcap" + boost::filesystem::path::preferred_separator +
                                             newSeriesInstanceUID.c_str() + boost::filesystem::path::preferred_separator + "output.json";
        if (!itksys::SystemTools::FileIsDirectory(output_out.parent_path().c_str())) {
          create_directories(output_out.parent_path());
        }
        std::ofstream out2(output_out.c_str());
        std::string res2 = redcap.dump(4) + "\n";
        out2 << res2;
        out2.close();

        // computational time
        boost::posix_time::ptime timeLocalEnd = boost::posix_time::microsec_clock::local_time();
        boost::posix_time::time_period tp(timeLocal, timeLocalEnd);
        resultJSON["wall_time"] = boost::posix_time::to_simple_string(timeLocalEnd - timeLocal);
        std::string res = resultJSON.dump(4) + "\n";
        // save the json information to a file as well, use folder names
        boost::filesystem::path json_out = output + boost::filesystem::path::preferred_separator + seriesIdentifier + "_" + newSeriesInstanceUID + ".json";
        std::ofstream out(json_out.c_str());
        out << res;
        out.close();
      }

    } // loop over series
  } catch (itk::ExceptionObject &ex) {
    std::cout << ex << std::endl;
    return EXIT_FAILURE;
  }

  if (verbose) {
    std::string res = resultJSON.dump(4) + "\n";
    fprintf(stdout, "%s", res.c_str());
  }

  return EXIT_SUCCESS;
}
