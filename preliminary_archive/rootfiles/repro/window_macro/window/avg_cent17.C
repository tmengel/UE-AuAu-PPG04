#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-9.920605,227.8704,56.21676);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent17_fx1058[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent17_fy1058[8] = { 0.2485813, 0.9818609, 2.925096, 7.26956, 13.51066, 21.65507, 31.75741, 40.69992 };
   Double_t g_avg_et_cent17_fex1058[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent17_fey1058[8] = { 0.0002663512, 0.001060927, 0.003189037, 0.008010317, 0.01504957, 0.0243983, 0.03600478, 0.04655624 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent17_fx1058,g_avg_et_cent17_fy1058,g_avg_et_cent17_fex1058,g_avg_et_cent17_fey1058);
   gre->SetName("g_avg_et_cent17");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent171058 = new TH1F("Graph_g_avg_et_cent171058","Graph",100,0,185.8);
   Graph_g_avg_et_cent171058->SetMinimum(0);
   Graph_g_avg_et_cent171058->SetMaximum(52.90989);
   Graph_g_avg_et_cent171058->SetDirectory(nullptr);
   Graph_g_avg_et_cent171058->SetStats(0);
   Graph_g_avg_et_cent171058->SetLineWidth(2);
   Graph_g_avg_et_cent171058->SetMarkerStyle(20);
   Graph_g_avg_et_cent171058->SetMarkerSize(1.2);
   Graph_g_avg_et_cent171058->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent171058->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent171058->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent171058->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent171058->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent171058->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent171058->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent171058->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent171058->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent171058->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent171058->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent171058->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent171058->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent171058->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent171058->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent171058->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent171058->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent171058->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent171058->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent171058->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent171058);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"34-36%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
