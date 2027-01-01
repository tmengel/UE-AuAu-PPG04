#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent36()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-1.013999,227.8704,5.745992);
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
   
   Double_t g_avg_et_cent36_fx1077[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent36_fy1077[8] = { 0.02558715, 0.1008771, 0.3000326, 0.7435673, 1.380429, 2.210166, 3.244479, 4.159994 };
   Double_t g_avg_et_cent36_fex1077[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent36_fey1077[8] = { 7.670755e-05, 0.0003053302, 0.0009194647, 0.00231272, 0.00436204, 0.007073405, 0.01044365, 0.01349906 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent36_fx1077,g_avg_et_cent36_fy1077,g_avg_et_cent36_fex1077,g_avg_et_cent36_fey1077);
   gre->SetName("g_avg_et_cent36");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent361077 = new TH1F("Graph_g_avg_et_cent361077","Graph",100,0,185.8);
   Graph_g_avg_et_cent361077->SetMinimum(0);
   Graph_g_avg_et_cent361077->SetMaximum(5.407992);
   Graph_g_avg_et_cent361077->SetDirectory(nullptr);
   Graph_g_avg_et_cent361077->SetStats(0);
   Graph_g_avg_et_cent361077->SetLineWidth(2);
   Graph_g_avg_et_cent361077->SetMarkerStyle(20);
   Graph_g_avg_et_cent361077->SetMarkerSize(1.2);
   Graph_g_avg_et_cent361077->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent361077->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent361077->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent361077->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent361077->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent361077->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent361077->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent361077->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent361077->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent361077->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent361077->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent361077->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent361077->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent361077->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent361077->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent361077->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent361077->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent361077->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent361077->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent361077->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent361077);
   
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
      tex = new TLatex(0.19,0.75,"72-74%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
